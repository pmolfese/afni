#!/usr/bin/env python3
"""M5 refit/alignment/streaming-BSR oracle audit; no coverage claim."""
import argparse
import os
from pathlib import Path
import subprocess
import numpy as np
import oracle


def run(binary, text, reverse=False):
    """Read per-draw statuses, immutable rows and successful numerical fits."""
    env=dict(os.environ); env.pop('PLS_AUDIT_REVERSE',None); env.pop('PLS_AUDIT_SUMMARY',None)
    if reverse: env['PLS_AUDIT_REVERSE']='1'
    proc=subprocess.run([str(binary)],input=text,text=True,capture_output=True,env=env)
    assert proc.returncode==0,proc.stderr
    lines=iter(proc.stdout.splitlines()); result={}
    for line in lines:
        draw,status=map(int,line.split()); rows=np.fromstring(next(lines),sep=' ',dtype=int)
        values=[] if status else [np.fromstring(next(lines),sep=' '),np.fromstring(next(lines),sep=' ')]
        result[draw]=(status,rows,values)
    return result


def align(reference, fit, side="v"):
    """Independent exhaustive assignment oracle for small retained spectra."""
    from itertools import permutations
    k,l=reference['rank'],fit['rank']
    du=reference['u'][:,:k].T @ fit['u'][:,:l]
    dv=reference['v'][:,:k].T @ fit['v'][:,:l]
    joint=(du+dv)/2
    assignments=list(permutations(range(l),k))
    totals=np.array([sum(abs(joint[i,j]) for i,j in enumerate(a)) for a in assignments])
    best=int(np.argmax(totals)); chosen=assignments[best]
    flags=np.zeros(k,dtype=int); subspace=True
    for i,j in enumerate(chosen):
        alternatives=[a for a in range(len(assignments)) if assignments[a][i]!=j]
        margin=totals[best]-max((totals[a] for a in alternatives),default=-np.inf)
        if abs(joint[i,j])<=1e-8 or margin<=1e-8: flags[i]|=4
        if any(totals[best]-totals[a]<=1e-8 and set(assignments[a])!=set(chosen) for a in alternatives):subspace=False
        for other in range(len(reference['s'])):
            if other!=i and abs(reference['s'][i]-reference['s'][other])<=1e-6*reference['s'][0]:
                flags[i]|=1
                if other>=k:subspace=False
        for other in range(len(fit['s'])):
            if other!=j and abs(fit['s'][j]-fit['s'][other])<=1e-6*fit['s'][0]:
                flags[i]|=2
                if other not in chosen:subspace=False
    signs=np.where(joint[np.arange(k),chosen]<0,-1,1)
    spaces=np.array([np.sum(du[:,chosen]**2)/k,np.sum(dv[:,chosen]**2)/k]) if subspace else None
    return fit[side][:,chosen]*signs,flags,spaces


def check_summary(binary,text,reference,fits,statuses,interval='percentile'):
    """Compare streaming Welford results with stored samples and two-pass SD."""
    env={**os.environ,'PLS_AUDIT_SUMMARY':'1','PLS_AUDIT_INTERVAL':interval}
    proc=subprocess.run([str(binary)],input=text,text=True,capture_output=True,env=env)
    assert proc.returncode==0,proc.stderr
    lines=[np.fromstring(line,sep=' ') for line in proc.stdout.splitlines()]
    header,actual_status,counts,flags,mean,se,bsr,valid,u_low,u_high,u_valid=lines[:11]
    assert len(lines)==(12 if interval=='cone' else 11)
    nb,p,k=map(int,header[:3]);assert nb==len(fits)
    np.testing.assert_array_equal(actual_status,statuses)
    expected_flags=np.zeros(k,dtype=int);samples=[[] for _ in range(k)];usamples=[[] for _ in range(k)];spaces=[]
    for fit in fits:
        if fit is None: expected_flags|=8;continue
        aligned,draw_flags,subspace=align(reference,fit);expected_flags|=draw_flags
        aligned_u,_,_=align(reference,fit,"u")
        if subspace is not None: spaces.append(subspace)
        for j in range(k):
            if not draw_flags[j]:
                samples[j].append(aligned[:,j]);usamples[j].append(aligned_u[:,j])
    np.testing.assert_array_equal(flags,expected_flags)
    np.testing.assert_array_equal(counts,[len(a) for a in samples])
    assert header[3]==len(spaces)
    expected_space=np.mean(spaces,axis=0) if spaces else [np.nan,np.nan]
    np.testing.assert_allclose(header[4:],expected_space,rtol=1e-10,atol=1e-12)
    expected_mean=np.full((p,k),np.nan);expected_se=expected_mean.copy();expected_bsr=expected_mean.copy()
    expected_valid=np.zeros((p,k),dtype=int)
    for j in range(k):
        if not expected_flags[j] and len(samples[j])==nb:
            arr=np.array(samples[j]);expected_mean[:,j]=arr.mean(axis=0);expected_se[:,j]=arr.std(axis=0,ddof=1)
            # An exactly constant column is zero even if a two-pass mean has
            # a rounding residual; Welford preserves exact repeated values.
            expected_se[np.ptp(arr,axis=0)==0,j]=0
            good=expected_se[:,j]>0;expected_valid[good,j]=1
            expected_bsr[good,j]=reference['v'][good,j]/expected_se[good,j]
    for actual,expected in ((mean,expected_mean),(se,expected_se),(bsr,expected_bsr)):
        np.testing.assert_allclose(actual.reshape(p,k),expected,rtol=1e-9,atol=1e-12)
    np.testing.assert_array_equal(valid.reshape(p,k),expected_valid)
    expected_u=np.full((2,reference['u'].shape[0],k),np.nan)
    expected_u_valid=np.zeros(expected_u.shape[1:],dtype=int)
    cutoffs=np.full(k,np.nan)
    for j in range(k):
        if not expected_flags[j] and len(usamples[j])==nb:
            if interval=='cone':
                from investigate_intervals import cone_intervals
                cutoff,bounds=cone_intervals(reference['u'][:,j:j+1],np.array(usamples[j])[:,:,None])
                cutoffs[j]=cutoff[0];expected_u[:,:,j]=bounds[:,:,0]
            else:expected_u[:,:,j]=np.quantile(usamples[j],[.025,.975],axis=0,method='linear')
            expected_u_valid[:,j]=1
    np.testing.assert_allclose(u_low.reshape(expected_u.shape[1:]),expected_u[0],rtol=1e-9,atol=1e-12)
    np.testing.assert_allclose(u_high.reshape(expected_u.shape[1:]),expected_u[1],rtol=1e-9,atol=1e-12)
    np.testing.assert_array_equal(u_valid.reshape(expected_u.shape[1:]),expected_u_valid)
    if interval=='cone':np.testing.assert_allclose(lines[11],cutoffs,rtol=1e-10,atol=1e-12)
    return int(np.count_nonzero(expected_valid))


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--bin',required=True)
    parser.add_argument('--interval',choices=['percentile','cone'],default='percentile')
    args=parser.parse_args(); binary=Path(args.bin).resolve(strict=True)
    rng=np.random.default_rng(20261201); successes=degeneracies=valid_ratios=0
    for nc in (1,3):
        for sizes in ([5],[3,5],[12],[8,12]):
            ns=sum(sizes); n=ns*nc
            sub=np.repeat(np.arange(ns),nc); grp=np.repeat(np.repeat(np.arange(len(sizes)),sizes),nc)
            cond=np.tile(np.arange(nc),ns); order=rng.permutation(n)
            sub,grp,cond=sub[order],grp[order],cond[order]
            # Dense group/condition codes follow first appearance, as in CLI.
            grp=np.array([list(dict.fromkeys(grp)).index(v) for v in grp])
            cond=np.array([list(dict.fromkeys(cond)).index(v) for v in cond])
            ids=[[str(v) for v in a] for a in (sub,grp,cond)]
            x=rng.normal(size=(n,4)).astype(np.float32);x[:,-1]=7
            y=rng.normal(size=(n,2)).astype(np.float32)
            for mode,norm in ((0,0),(0,1),(1,1)):
                if mode and nc==1: continue
                reference=(oracle.task(x,*ids) if mode else oracle.behavior(x,y,*ids,['correlation','covariance'][norm]))
                text=' '.join(map(str,[mode,norm,n,ns,len(sizes),nc,4,2,25,41,1]))+'\n'
                text+='\n'.join(' '.join(map(str,r)) for r in zip(sub,grp,cond))+'\n'
                text+=' '.join(map(str,x.ravel()))+'\n'
                if not mode:text+=' '.join(map(str,y.ravel()))+'\n'
                actual=run(binary,text);reverse=run(binary,text,True)
                assert len(actual)==25
                fits=[];statuses=[]
                for draw,(status,rows,values) in actual.items():
                    other=reverse[draw];assert other[0]==status
                    np.testing.assert_array_equal(rows,other[1])
                    for a,b in zip(values,other[2]):np.testing.assert_array_equal(a,b)
                    # Original-row condition, group and whole-profile pairing.
                    np.testing.assert_array_equal(cond[rows],cond)
                    np.testing.assert_array_equal(grp[rows],grp)
                    for subject in range(ns):assert len(set(sub[rows[sub==subject]]))==1
                    expected_status=0;bx=x[rows];by=y[rows]
                    if not mode:
                        for _,_,indices in reference['cells']:
                            if np.any(np.ptp(bx[indices][:,reference['valid']],axis=0)==0):expected_status=1;break
                            if np.any(np.ptp(by[indices],axis=0)==0):expected_status=2;break
                    if not expected_status:
                        fit=(oracle.task(bx,*ids) if mode else oracle.behavior(bx,by,*ids,['correlation','covariance'][norm]))
                        if fit['rank']<reference['rank']:expected_status=3
                    assert status==expected_status,(mode,norm,status,expected_status)
                    statuses.append(status);fits.append(None if status else fit)
                    if status:degeneracies+=1;continue
                    np.testing.assert_allclose(values[0],fit['r'].ravel(),rtol=1e-10,atol=1e-12)
                    np.testing.assert_allclose(values[1],fit['s'],rtol=1e-10,atol=1e-12)
                    successes+=1
                valid_ratios+=check_summary(binary,text,reference,fits,statuses,args.interval)
                # Reorder explicit subject draws, not RNG evaluation: streaming
                # moments agree with a stored two-pass reference in both orders.
                source=[]
                for status,rows,values in actual.values():
                    source.append([sub[rows[np.flatnonzero(sub==s)[0]]] for s in range(ns)])
                header,rest=text.split('\n',1);fields=header.split();fields[-1]='0'
                reversed_text=' '.join(fields)+'\n'+rest+' '.join(map(str,np.array(source)[::-1].ravel()))+'\n'
                check_summary(binary,reversed_text,reference,fits[::-1],statuses[::-1],args.interval)
    assert valid_ratios>0, 'No nondegenerate BSRs exercised'
    print(f'PASS {valid_ratios} valid BSR entries; bootstrap oracle: {successes} fits, {degeneracies} explicit degeneracies; matching/streaming BSRs, unit-U intervals and reverse-order parity')


if __name__=='__main__':main()
