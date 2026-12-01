#!/usr/bin/env python3
"""Frozen M5 unit-U percentile coverage/failure-policy audit; no universal claim.

Run with --bin production bootstrap adapter --out a new directory. --smoke
checks wiring only. All datasets/draws are retained; no redraw or tuning.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import permutations
import json
import os
from pathlib import Path
import subprocess
import time
import numpy as np
from scipy.stats import beta
import oracle
from test_bootstrap import align

PROTOCOL = dict(version='m5_gaussian_v1',seed=2026113005,datasets=1000,draws=499,
    level=.95,features=3,behaviors=2,subject_variance_fraction=.5,
    scenarios=[dict(name='behavior_correlation_single',mode='behavior',norm='correlation',sizes=[64],nc=1),
               dict(name='behavior_covariance_single',mode='behavior',norm='covariance',sizes=[64],nc=1),
               dict(name='behavior_correlation_repeated',mode='behavior',norm='correlation',sizes=[32,48],nc=3),
               dict(name='behavior_covariance_repeated',mode='behavior',norm='covariance',sizes=[32,48],nc=3),
               dict(name='task_single',mode='task',norm='covariance',sizes=[64],nc=3),
               dict(name='task_groups',mode='task',norm='covariance',sizes=[32,48],nc=3)],
    estimand='First two population unit-U modes matched to sample modes for coverage accounting only; bootstrap itself aligns to observed fit.',
    gate='Flag undercoverage when one-sided 99% Clopper-Pearson lower bound on noncoverage exceeds .05, Bonferroni across all predeclared coordinate/mode intervals. Flag undefined rate above 1%. No universal acceptance from absence of flags.',
    stress='Separate small/discrete and near-tied cases are not in the regular Gaussian coverage family; report their undefined rate without redraw.')


def matrices(sc,did,sid):
    rng=np.random.default_rng(np.random.SeedSequence([PROTOCOL['seed'],sid,did]))
    ns=sum(sc['sizes']);nc=sc['nc'];groups=np.repeat(np.arange(len(sc['sizes'])),sc['sizes'])
    angle=.6;u=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
    v=np.linalg.qr(np.array([[1.,2.],[2.,-.5],[.7,1.]]))[0]
    scales=1+.5*np.arange(len(sc['sizes']))
    if sc['mode']=='behavior':
        cross=u@np.diag([.65,.30])@v.T
        covariance=np.block([[np.eye(3),cross.T],[cross,np.eye(2)]])
        L=np.linalg.cholesky(covariance)
        common=rng.normal(size=(ns,1,5))@L.T;noise=rng.normal(size=(ns,nc,5))@L.T
        z=(common+noise)/np.sqrt(2)*scales[groups,None,None]
        x=z[:,:,:3];y=z[:,:,3:]
        truth=np.vstack([cross*(scales[g]**2 if sc['norm']=='covariance' else 1) for g in range(len(sc['sizes'])) for _ in range(nc)])
    else:
        h=np.array([[-1/np.sqrt(2),-1/np.sqrt(6)],[1/np.sqrt(2),-1/np.sqrt(6)],[0,2/np.sqrt(6)]])
        means=h@u@np.diag([1.2,.7])@v.T
        common=rng.normal(size=(ns,1,3));noise=rng.normal(size=(ns,nc,3))
        x=means[None,:,:]+(common+noise)/np.sqrt(2)*scales[groups,None,None]
        y=np.zeros((ns,nc,2));truth=np.vstack([means for _ in sc['sizes']])
    return x.reshape(ns*nc,3).astype(np.float32),y.reshape(ns*nc,2).astype(np.float32),groups,oracle.decompose(truth),int(rng.integers(1,2147483647))


def evaluate(job):
    binary,sc,sid,did,draws=job
    record=dict(scenario=sc['name'],dataset=did)
    try:
        x,y,groups,truth,seed=matrices(sc,did,sid);nc=sc['nc'];ns=len(groups)
        sub=np.repeat(np.arange(ns),nc);grp=np.repeat(groups,nc);cond=np.tile(np.arange(nc),ns)
        header=[int(sc['mode']=='task'),int(sc['norm']=='covariance'),len(x),ns,len(sc['sizes']),nc,3,2,draws,seed,1]
        text=' '.join(map(str,header))+'\n'+'\n'.join(' '.join(map(str,row)) for row in zip(sub,grp,cond))+'\n'
        text+=' '.join(map(str,x.ravel()))+'\n'
        if sc['mode']=='behavior':text+=' '.join(map(str,y.ravel()))+'\n'
        result=subprocess.run([binary],input=text,text=True,capture_output=True,
            env={**os.environ,'PLS_AUDIT_SUMMARY':'1','PLS_AUDIT_COVERAGE':'1','OMP_NUM_THREADS':'1'})
        if result.returncode:raise RuntimeError(result.stderr)
        rows=[np.fromstring(row,sep=' ') for row in result.stdout.splitlines()]
        k,r,nu,p=rows[0].astype(int)
        fit=dict(rank=k,s=rows[1],u=rows[2].reshape(nu,r),v=rows[3].reshape(p,r))
        lower,upper=rows[4].reshape(nu,k),rows[5].reshape(nu,k);valid=rows[6].reshape(nu,k).astype(bool)
        _,flags,_=align(truth,fit)
        joint=(truth['u'][:,:2].T@fit['u'][:,:k]+truth['v'][:,:2].T@fit['v'][:,:k])/2
        candidates=list(permutations(range(k),2))
        chosen=max(candidates,key=lambda a:sum(abs(joint[i,j]) for i,j in enumerate(a)))
        covered=[];usable=[]
        for i,j in enumerate(chosen):
            sign=1 if joint[i,j]>=0 else -1
            low=lower[:,j] if sign>0 else -upper[:,j];high=upper[:,j] if sign>0 else -lower[:,j]
            good=valid[:,j] & (flags[i]==0)
            usable.append(good);covered.append(good & (low<=truth['u'][:,i]) & (high>=truth['u'][:,i]))
        record.update(seed=seed,usable=np.array(usable).astype(int).ravel().tolist(),
            covered=np.array(covered).astype(int).ravel().tolist(),refit_counts=rows[8].astype(int).tolist())
    except Exception as exc:record['failure']=str(exc)
    return record


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--bin',required=True);ap.add_argument('--out',required=True)
    ap.add_argument('--smoke',action='store_true');ap.add_argument('--workers',type=int,default=4)
    args=ap.parse_args();binary=str(Path(args.bin).resolve(strict=True));out=Path(args.out);out.mkdir(parents=True,exist_ok=False)
    datasets,draws=(3,19) if args.smoke else (PROTOCOL['datasets'],PROTOCOL['draws'])
    protocol={**PROTOCOL,'actual_datasets':datasets,'actual_draws':draws,'smoke':args.smoke}
    (out/'protocol.json').write_text(json.dumps(protocol,indent=2)+'\n')
    jobs=[(binary,sc,sid,did,draws) for sid,sc in enumerate(PROTOCOL['scenarios']) for did in range(datasets)]
    start=time.monotonic();records=[]
    with (out/'datasets.jsonl').open('w') as fp,ProcessPoolExecutor(args.workers) as pool:
        for rec in pool.map(evaluate,jobs,chunksize=5):
            records.append(rec);fp.write(json.dumps(rec)+'\n');fp.flush()
            if len(records)%100==0:print(f'{len(records)}/{len(jobs)} datasets; {time.monotonic()-start:.1f}s',flush=True)
    family=sum(2*len(sc['sizes'])*sc['nc']*(2 if sc['mode']=='behavior' else 1) for sc in PROTOCOL['scenarios'])
    report=dict(protocol=protocol['version'],smoke=args.smoke,datasets=len(records),failures=[r for r in records if 'failure' in r],family=family,scenarios=[])
    for sc in PROTOCOL['scenarios']:
        valid=[r for r in records if r['scenario']==sc['name'] and 'failure' not in r]
        if not valid:continue
        usable=np.sum([r['usable'] for r in valid],axis=0);covered=np.sum([r['covered'] for r in valid],axis=0)
        missed=usable-covered
        lower=np.array([beta.ppf(.01/family,m,u-m+1) if m else 0 for m,u in zip(missed,usable)])
        report['scenarios'].append(dict(name=sc['name'],usable=usable.tolist(),covered=covered.tolist(),
            conditional_coverage=np.divide(covered,usable,out=np.full(len(usable),np.nan),where=usable>0).tolist(),
            undefined_rate=(1-usable/datasets).tolist(),noncoverage_lower99_bonferroni=lower.tolist(),
            undercoverage_flags=int(np.sum(lower>.05)),undefined_flags=int(np.sum(usable<.99*datasets))))
    report['elapsed_seconds']=time.monotonic()-start
    report['passed']=not report['failures'] and all(
        not s['undercoverage_flags'] and not s['undefined_flags'] for s in report['scenarios'])
    (out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({key:report[key] for key in ('datasets','family','elapsed_seconds')}))
    print('failures',len(report['failures']),'undercoverage flags',sum(s['undercoverage_flags'] for s in report['scenarios']),
          'undefined flags',sum(s['undefined_flags'] for s in report['scenarios']))
    if report['failures'] or (not args.smoke and not report['passed']):raise SystemExit(1)


if __name__=='__main__':main()
