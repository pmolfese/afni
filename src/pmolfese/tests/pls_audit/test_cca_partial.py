#!/usr/bin/env python3
"""M8c independent residual-projector and sequential-inference reference checks."""
import argparse
import json
import os
from pathlib import Path
import subprocess

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.linalg import hadamard, null_space, qr, svd, svdvals
from scipy.io import savemat
from test_cca_inference import canonical, RTOL, ATOL
from test_cca import eigen_reference


def driver_fit(binary,x,y,z,draws=199,seed=13,exact=False,px=0,py=0,rows=None,dump=True,good=True):
    """Run production partial CCA; maps address residual coordinates, never subjects."""
    x,y,z=(np.asarray(a,np.float32) for a in (x,y,z))
    option='--cca-partial-replay' if rows is not None else '--cca-partial-dump' if dump else '--cca-partial'
    header=[len(x),x.shape[1],y.shape[1],px,py,len(rows) if rows is not None else draws,seed,int(exact)]
    lines=[' '.join(map(str,header))]+[' '.join(map(str,a.ravel())) for a in (x,y)]
    lines += [str(z.shape[1]),' '.join(map(str,z.ravel()))]
    if rows is not None: lines.append(' '.join(map(str,np.asarray(rows).ravel())))
    proc=subprocess.run([str(binary),option],input='\n'.join(lines)+'\n',capture_output=True,text=True,
                        env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
    assert (proc.returncode==0)==good,proc.stdout+proc.stderr
    assert 'runtime error:' not in proc.stderr and 'ERROR: AddressSanitizer' not in proc.stderr,proc.stderr
    if not good: return proc.stderr
    data=proc.stdout.splitlines();k,np_,is_exact,rx,ry=map(int,data[0].split())
    result=dict(k=k,nperm=np_,is_exact=is_exact,rx=rx,ry=ry)
    for key,line,dtype in zip(('rho','mode_flags','test_flags','count','p','p_fwer'),data[1:7],(float,int,int,int,float,float)):
        result[key]=np.array(line.split(),dtype=dtype)
    if dump or rows is not None:
        values=np.array([line.split() for line in data[7:7+np_]],float)
        result['statistics']=values[:,:k];result['rows']=values[:,k:].astype(int)
        _,n,nz,rank,d=data[7+np_].split();n,nz,rank,d=map(int,(n,nz,rank,d))
        result.update(nuisance_rank=rank,d=d)
        shapes=[(n,d),(d,x.shape[1]),(d,y.shape[1]),(x.shape[1],k),(y.shape[1],k),
                (x.shape[1],k),(y.shape[1],k),(n,k),(n,k)]
        for key,line,shape in zip(('basis','x','y','xweight','yweight','xloading','yloading','xs','ys'),data[8+np_:],shapes):
            result[key]=np.array(line.split(),float).reshape(shape)
    return result


def residualize(x,z):
    """Independent SVD projector including intercept, with unit-norm nuisance columns."""
    x,z=(np.asarray(a,np.float32).astype(float) for a in (x,z))
    z-=z.mean(0);norm=np.linalg.norm(z,axis=0);z[:,norm>0]/=norm[norm>0]
    u,s,_=svd(z,full_matrices=False)
    rank=int(np.count_nonzero(s>1e-10*s[0])) if s[0] else 0
    design=np.column_stack((np.ones(len(z))/np.sqrt(len(z)),u[:,:rank]))
    projector=np.eye(len(z))-design@design.T
    centered=x-x.mean(0);residual=projector@centered
    residual[:,np.linalg.norm(residual,axis=0)<=1e-10*np.linalg.norm(centered,axis=0)]=0
    return residual,projector,rank+1


def retained(x,cap):
    """Retain numerical residual PCA rank without recentering residual coordinates."""
    _,s,v=svd(x,full_matrices=False)
    rank=int(np.count_nonzero(s>1e-10*s[0]));r=min(rank,cap) if cap else rank
    return x if r==x.shape[1] else x@v[:r].T


def oracle(x,y,rows):
    """Independent uncentered QR tail fits, coefficient complements and closed tests."""
    a,b,rho=canonical(x,y);k=len(rho);d=len(x)
    u=x@np.column_stack((a,null_space(a.T)));v=y@np.column_stack((b,null_space(b.T)))
    stats=np.full((len(rows),k),np.nan);flags=np.zeros(k,int)
    count=np.full(k,-1,int);p=np.full(k,np.nan);closed=p.copy();blocked=False
    for j in range(k):
        if x.shape[1]+y.shape[1]>d or rho[0]>=1-1e-6: flags[j]=2
        elif j and rho[j-1]-rho[j]<=1e-6: flags[j]=1
        if flags[j]: blocked=True;continue
        qx=qr(u[:,j:],mode='economic')[0];qy=qr(v[:,j:],mode='economic')[0]
        for i,row in enumerate(rows):
            values=svdvals(qx.T@qy[row]);values=np.where(values>=1-64*np.finfo(float).eps*d,1,values)
            with np.errstate(divide='ignore'): stats[i,j]=-np.log1p(-values*values).sum()
        if rho[j]<=1e-10: stats[0,j]=0
        eps=64*np.finfo(float).eps*np.maximum(stats[:,j],stats[0,j])
        count[j]=np.count_nonzero(stats[:,j]>=stats[0,j]-eps);p[j]=count[j]/len(rows)
        if blocked: flags[j]|=4
        else: closed[j]=max(p[:j+1])
    return dict(rho=rho,statistics=stats,test_flags=flags,count=count,p=p,p_fwer=closed)


def fixtures():
    """Predeclared continuous, rank-deficient and analytic degenerate cases."""
    rng=np.random.default_rng(2026120218);cases=[]
    for name,n,p,q,nz,px,py,exact in (
        ('exact-equal',8,2,2,2,0,0,True),('exact-x-wide',10,3,2,2,0,0,True),
        ('mc-x-wide',40,5,3,3,0,0,False),('mc-y-wide',40,3,5,3,0,0,False),
        ('pca',40,10,8,3,5,3,False),('redundant-z',40,5,3,2,0,0,False),
        ('constant-z',40,5,3,1,0,0,False),('explained-feature',40,5,3,2,0,0,False)):
        z=rng.normal(size=(n,nz)).astype(np.float32)
        if name=='constant-z': z[:]=2
        x=rng.normal(size=(n,p))@np.triu(np.eye(p)+.35)
        y=rng.normal(size=(n,q))@np.triu(np.eye(q)+.25);y[:,0]+=.7*x[:,0]
        x+=z@rng.normal(size=(nz,p))*4;y+=z@rng.normal(size=(nz,q))*3
        if name=='redundant-z': z=np.column_stack((z,z[:,0],np.ones(n)))
        if name=='explained-feature': x[:,0]=z[:,0];y[:,0]=1
        cases.append((name,x,y,z,px,py,exact,True))
    h=hadamard(16)[:,1:].astype(float);z=h[:,10:12]
    cases += [('zero',h[:,:2],h[:,2:4],z,0,0,False,False),
              ('tied-cut',h[:,:3],h[:,:3]*[.6,.6,.2]+h[:,3:6]*np.sqrt(1-np.array([.6,.6,.2])**2),z,0,0,False,False),
              ('unit',h[:,:2],h[:,:2],z,0,0,False,False),
              ('forced',rng.normal(size=(10,5)),rng.normal(size=(10,4)),rng.normal(size=(10,2)),0,0,False,False)]
    return cases


def audit(binary,export=None):
    """Check residual geometry and all statistics before external reference export."""
    external=[]
    for name,x,y,z,px,py,exact,matlab in fixtures():
        actual=driver_fit(binary,x,y,z,px=px,py=py,exact=exact)
        basis=actual['basis'];xr,projector,rank=residualize(x,z);yr,_,_=residualize(y,z)
        assert actual['nuisance_rank']==rank
        assert_allclose(basis.T@basis,np.eye(actual['d']),rtol=RTOL,atol=ATOL)
        assert_allclose(basis@basis.T,projector,rtol=RTOL,atol=ATOL)
        for key,res in (('x',xr),('y',yr)):
            assert_allclose(actual[key],basis.T@res,rtol=RTOL,atol=ATOL)
            assert_allclose(actual[key+'s'],res@actual[key+'weight'],rtol=RTOL,atol=ATOL)
            scores=actual[key+'s']
            assert_allclose(scores.T@scores/actual['d'],np.eye(actual['k']),rtol=RTOL,atol=ATOL)
            norm=np.linalg.norm(res,axis=0)
            loading=np.full_like(actual[key+'loading'],np.nan)
            keep=norm>1e-10
            loading[keep]=res[:,keep].T@scores/norm[keep,None]/np.sqrt(actual['d'])
            assert_allclose(actual[key+'loading'],loading,rtol=RTOL,atol=ATOL)
        # Feature-covariance eigen-whitening independently checks original
        # coefficients, not just the projection identity using C's own weights.
        _,wx,wy,_,_=eigen_reference(xr,yr,px,py)
        identified=actual['mode_flags']==0
        scale=np.sqrt(actual['d']/(len(x)-1))
        for key,reference in (('xweight',wx),('yweight',wy)):
            assert_allclose(actual[key][:,identified],reference[:,identified]*scale,
                            rtol=RTOL,atol=ATOL,err_msg=name+': '+key)
        xx,yy=retained(basis.T@xr,px),retained(basis.T@yr,py)
        expected=oracle(xx,yy,actual['rows'])
        for key in ('rho','statistics'): assert_allclose(actual[key],expected[key],rtol=RTOL,atol=ATOL,err_msg=name)
        for key in ('test_flags','count','p','p_fwer'): assert_array_equal(actual[key],expected[key],err_msg=name+key)
        again=driver_fit(binary,x,y,z,px=px,py=py,rows=actual['rows'],exact=actual['is_exact'])
        for key in actual: assert_array_equal(actual[key],again[key],err_msg=name+': replay '+key)
        if name=='zero': assert actual['p'][0]==1 and np.isnan(actual['p_fwer'][1])
        if name=='tied-cut': assert_array_equal(actual['test_flags'],[0,1,4])
        if name in ('unit','forced'): assert np.isnan(actual['p']).all()
        if name=='explained-feature':
            assert np.all(actual['xweight'][0]==0) and np.isnan(actual['xloading'][0]).all()
        if matlab:
            # Keep the nuisance effects in the reference inputs. Only the
            # prespecified/required residual PCA feature reduction is shared.
            raw=[]
            for original,res,cap in ((x,xr,px),(y,yr,py)):
                _,singular,v=svd(res,full_matrices=False)
                r=int(np.count_nonzero(singular>1e-10*singular[0]));r=min(r,cap) if cap else r
                original=np.asarray(original,np.float32).astype(float)
                raw.append(original if r==original.shape[1] else original@v[:r].T)
            external.append(dict(name=name,X=raw[0],Y=raw[1],Z=np.asarray(z,np.float32).astype(float),
                                 Q=basis,Pset=(actual['rows']+1).T,rho=actual['rho'],pfwer=actual['p_fwer']))
        print('PASS partial CCA',name,flush=True)
    if export: savemat(export,{'fixtures':np.array(external,dtype=object)})
    _,x,y,z,*_=fixtures()[2];d=len(x)-4;rows=np.tile(np.arange(d),(2,1))
    driver_fit(binary,x,y,z,rows=rows)
    for slot,index,value in ((0,0,1),(1,0,1),(1,0,-1),(1,0,d)):
        bad=rows.copy();bad[slot,index]=value;driver_fit(binary,x,y,z,rows=bad,good=False)
    for xx,yy,zz in ((z,y,z),(x,z,z),(x,y,np.eye(len(x))),
                     (x,y,np.full_like(z,np.nan)),(x*np.nan,y,z),(x,y*np.inf,z)):
        driver_fit(binary,xx,yy,zz,good=False)
    # A tied PCA cut stays invalid after nuisance removal.
    h=hadamard(16)[:,1:].astype(float)
    driver_fit(binary,h[:,:3],h[:,3:5],h[:,10:12],px=2,good=False)
    print('PASS malformed residual maps, zero residual rank, nonfinite and tied PCA guards',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--driver',type=Path,required=True)
    parser.add_argument('--export-matlab',type=Path)
    args=parser.parse_args();audit(args.driver.resolve(strict=True),args.export_matlab)
