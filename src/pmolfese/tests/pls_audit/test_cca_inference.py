#!/usr/bin/env python3
"""M8b independent sequential CCA oracle and production adapter contracts.

The independent QR algorithm works in original/full-rank PCA coordinates and
uses scipy.linalg.null_space on the canonical coefficients, matching the pinned
PermCCA construction. External MATLAB tests execute unmodified PermCCA.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.linalg import hadamard, null_space, qr, solve_triangular, svd, svdvals
from scipy.io import savemat

RTOL, ATOL = 1e-9, 1e-10
PIN = 'f08f686c3cf47742320a0707e03effca8b896ebf'


def driver_fit(binary, x, y, draws=199, seed=13, exact=False, px=0, py=0, rows=None, dump=True, good=True):
    """Run the production C adapter with explicit inputs and an immutable mapping set."""
    x,y=np.asarray(x,np.float32),np.asarray(y,np.float32)
    option='--cca-replay' if rows is not None else '--cca-dump' if dump else '--cca'
    header=[len(x),x.shape[1],y.shape[1],px,py,len(rows) if rows is not None else draws,seed,int(exact)]
    lines=[' '.join(map(str,header)), ' '.join(map(str,x.ravel())), ' '.join(map(str,y.ravel()))]
    if rows is not None: lines.append(' '.join(map(str,np.asarray(rows).ravel())))
    proc=subprocess.run([str(binary),option],input='\n'.join(lines)+'\n',capture_output=True,text=True,
                        env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
    assert (proc.returncode==0)==good,proc.stdout+proc.stderr
    assert 'runtime error:' not in proc.stderr and 'ERROR: AddressSanitizer' not in proc.stderr,proc.stderr
    if not good: return None
    data=proc.stdout.splitlines(); k,np_,is_exact,rx,ry=map(int,data[0].split())
    result=dict(k=k,nperm=np_,is_exact=is_exact,rx=rx,ry=ry)
    for key,line,dtype in zip(('rho','mode_flags','test_flags','count','p','p_fwer'),data[1:7],(float,int,int,int,float,float)):
        result[key]=np.array(line.split(),dtype=dtype)
    if dump or rows is not None:
        values=np.array([line.split() for line in data[7:]],float)
        result['statistics']=values[:,:k];result['rows']=values[:,k:].astype(int)
    return result


def coordinates(z, cap):
    """Use original coordinates at full rank; reduce only when rank/PCA requires it."""
    z=np.asarray(z,np.float32).astype(float);z=z-z.mean(0)
    _,s,v=svd(z,full_matrices=False)
    rank=min(len(z)-1,int(np.count_nonzero(s>s[0]*1e-10)))
    retained=min(rank,cap) if cap else rank
    return z if retained==z.shape[1] else z@v[:retained].T


def canonical(x,y):
    """Independent full-rank QR/SVD coefficients with sample-unit score variance."""
    qx,rx=qr(x,mode='economic');qy,ry=qr(y,mode='economic')
    left,rho,right=svd(qx.T@qy,full_matrices=False)
    a=solve_triangular(rx,left)*np.sqrt(len(x)-1)
    b=solve_triangular(ry,right.T)*np.sqrt(len(x)-1)
    return a,b,np.minimum(rho,1)


def oracle(x,y,rows,px=0,py=0):
    """Sequential QR refits including coefficient null spaces and closed testing."""
    x,y=coordinates(x,px),coordinates(y,py)
    a,b,rho=canonical(x,y);k=len(rho)
    u=x@np.column_stack((a,null_space(a.T)))
    v=y@np.column_stack((b,null_space(b.T)))
    stats=np.full((len(rows),k),np.nan);flags=np.zeros(k,int)
    counts=np.full(k,-1,int);p=np.full(k,np.nan);closed=np.full(k,np.nan)
    blocked=False
    for j in range(k):
        if x.shape[1]+y.shape[1]>len(x)-1 or rho[0]>=1-1e-6: flags[j]=2
        elif j and rho[j-1]-rho[j]<=1e-6: flags[j]=1
        if flags[j]: blocked=True;continue
        qx=qr(u[:,j:],mode='economic')[0];qy=qr(v[:,j:],mode='economic')[0]
        for i,row in enumerate(rows):
            values=svdvals(qx.T@qy[row])
            values=np.where(values>=1-64*np.finfo(float).eps*len(x),1,values)
            with np.errstate(divide='ignore'):
                stats[i,j]=-np.log1p(-values*values).sum()
        if rho[j]<=1e-10: stats[0,j]=0
        eps=64*np.finfo(float).eps*np.maximum(stats[:,j],stats[0,j])
        counts[j]=np.count_nonzero(stats[:,j]>=stats[0,j]-eps)
        p[j]=counts[j]/len(rows)
        if blocked: flags[j]|=4
        else: closed[j]=max(p[:j+1])
    return dict(rho=rho,statistics=stats,test_flags=flags,count=counts,p=p,p_fwer=closed)


def fixtures():
    """Fixed continuous and analytic cases selected before any reference runs."""
    rng=np.random.default_rng(2026120210)
    result=[]
    for name,n,p,q,px,py,exact in (
        ('exact-equal',6,2,2,0,0,True),('exact-x-wide',7,3,2,0,0,True),
        ('exact-y-wide',7,2,3,0,0,True),('mc-x-wide',40,5,3,0,0,False),
        ('mc-y-wide',40,3,5,0,0,False),('pca',40,10,8,5,3,False)):
        x=rng.normal(size=(n,p));y=rng.normal(size=(n,q))
        # Within-block correlations make incorrect null-space completion visible.
        x=x@np.triu(np.ones((p,p))*.35+np.eye(p))
        y=y@np.triu(np.ones((q,q))*.25+np.eye(q))
        y[:,0]+=.7*x[:,0]
        result.append((name,x.astype(np.float32),y.astype(np.float32),px,py,exact,True))
    x=rng.normal(size=(30,3)).astype(np.float32);y=rng.normal(size=(30,2)).astype(np.float32)
    result.append(('deficient',np.column_stack((x,x[:,0],np.ones(30))),np.column_stack((y,y[:,0])),0,0,False,True))
    h=hadamard(8)[:,1:].astype(float)
    result.extend([
        ('zero',h[:,:2],h[:,2:4],0,0,False,False),
        ('tied-cut',h[:,:3],h[:,:3]*[.6,.6,.2]+h[:,3:6]*np.sqrt(1-np.array([.6,.6,.2])**2),0,0,False,False),
        ('unit',h[:,:2],h[:,:2],0,0,False,False),
        ('forced',rng.normal(size=(6,5)),rng.normal(size=(6,2)),0,0,False,False)])
    return result


def audit(binary, export=None):
    """Check every statistic/count, replay, degeneracy flag and malformed mapping."""
    external=[]
    for name,x,y,px,py,exact,matlab in fixtures():
        actual=driver_fit(binary,x,y,exact=exact,px=px,py=py)
        expected=oracle(x,y,actual['rows'],px,py)
        assert_allclose(actual['rho'],expected['rho'],rtol=RTOL,atol=ATOL,err_msg=name)
        assert_array_equal(actual['test_flags'],expected['test_flags'],err_msg=name)
        assert_allclose(actual['statistics'],expected['statistics'],rtol=RTOL,atol=ATOL,err_msg=name)
        for key in ('count','p','p_fwer'): assert_array_equal(actual[key],expected[key],err_msg=name+': '+key)
        replay=driver_fit(binary,x,y,px=px,py=py,rows=actual['rows'],exact=actual['is_exact'])
        for key in actual: assert_array_equal(actual[key],replay[key],err_msg=name+': replay '+key)
        if name=='zero': assert actual['p'][0]==1 and np.isnan(actual['p_fwer'][1])
        if name=='tied-cut': assert_array_equal(actual['test_flags'],[0,1,4])
        if name in ('unit','forced'): assert np.isnan(actual['p']).all()
        if matlab:
            external.append(dict(name=name,X=coordinates(x,px),Y=coordinates(y,py),
                                 Pset=(actual['rows']+1).T,rho=actual['rho'],pfwer=actual['p_fwer']))
        print('PASS CCA inference',name,flush=True)
    if export:
        savemat(export,{'fixtures':np.array(external,dtype=object)})
    x,y=fixtures()[3][1:3];n=len(x)
    rows=np.tile(np.arange(n),(2,1))
    driver_fit(binary,x,y,rows=rows)  # repeated identity is a valid Monte Carlo draw
    for slot,index,value in ((0,0,1),(1,0,1),(1,0,-1),(1,0,n)):
        bad=rows.copy();bad[slot,index]=value;driver_fit(binary,x,y,rows=bad,good=False)
    print('PASS invalid maps and repeated identity',flush=True)
    # Preserve every failure from the first full calibration as a fixed
    # numerical regression. The scientific seed/budget/gates are unchanged.
    from calibrate_cca import synthetic, SCENARIOS
    regressions=[(0,171),(0,248),(0,1119),(0,1164),(0,1176),(0,1272),(0,1912),(0,1945),
                 (1,690),(1,1269),(2,406),(2,1832),(3,1043),(3,1468),(3,1574),(3,1854),
                 (5,650),(6,1355),(6,1576),(7,1094),(7,1680),(7,1838)]
    for sid,did in regressions:
        x,y=synthetic(sid,did);sc=SCENARIOS[sid]
        actual=driver_fit(binary,x,y,draws=19,px=sc.get('px',0),py=sc.get('py',0))
        expected=oracle(x,y,actual['rows'],sc.get('px',0),sc.get('py',0))
        assert_allclose(actual['statistics'],expected['statistics'],rtol=RTOL,atol=ATOL)
        assert_array_equal(actual['count'],expected['count'])
        assert_array_equal(actual['p_fwer'],expected['p_fwer'])
    print('PASS all 22 fixed tail-whitening regressions',flush=True)



if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--driver',type=Path,required=True)
    parser.add_argument('--export-matlab',type=Path)
    args=parser.parse_args()
    audit(args.driver.resolve(strict=True),args.export_matlab)
