#!/usr/bin/env python3
"""Compare the M8d production API with the frozen exact cluster/PermCCA fixtures.

The frozen reference module is imported without edits. This driver adapter also
supports the separately frozen calibration, including actual AFNI whole-block
permutation generation. No 3dCCA command options are involved.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.linalg import svdvals
from test_cca_restricted import fixtures, expected_case, theil_clusters, whole_cluster_maps, RTOL, ATOL
from test_cca_inference import driver_fit as ordinary_fit


def driver_fit(binary, x, y, c, members, dropped=None, draws=199, seed=13,
               exact=False, px=0, py=0, rows=None, dump=True, good=True):
    """Use raw float X/Y and double cluster C; optional maps are complete row maps."""
    x,y=(np.asarray(a,np.float32) for a in (x,y))
    n,p=x.shape;q=y.shape[1];g=n//members
    c=np.empty((g,0)) if c is None else np.asarray(c,float)
    nc=c.shape[1];d=(g-nc)*members
    dropped=np.array([],dtype=int) if dropped is None else np.asarray(dropped,int)
    option='--cca-cluster-replay' if rows is not None else '--cca-cluster-dump' if dump else '--cca-cluster'
    header=[n,p,q,px,py,len(rows) if rows is not None else draws,seed,int(exact)]
    lines=[' '.join(map(str,header)),' '.join(map(str,x.ravel())),' '.join(map(str,y.ravel())),
           ' '.join(map(str,[g,members,nc,len(dropped)])),' '.join(map(str,c.ravel())),
           ' '.join(map(str,dropped))]
    if rows is not None:lines.append(' '.join(map(str,np.asarray(rows).ravel())))
    proc=subprocess.run([str(binary),option],input='\n'.join(lines)+'\n',text=True,capture_output=True,
                        env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
    if (proc.returncode==0)!=good:
        raise AssertionError(proc.stdout+proc.stderr)
    assert 'runtime error:' not in proc.stderr and 'ERROR: AddressSanitizer' not in proc.stderr,proc.stderr
    if not good:return proc.stderr
    lines=proc.stdout.splitlines()
    k,np_,is_exact,rx,ry=map(int,lines[0].split())
    result=dict(k=k,nperm=np_,is_exact=is_exact,rx=rx,ry=ry)
    for key,line,dtype in zip(('rho','mode_flags','test_flags','count','p','p_fwer'),lines[1:7],(float,int,int,int,float,float)):
        result[key]=np.array(line.split(),dtype=dtype)
    if dump or rows is not None:
        values=np.array([line.split() for line in lines[7:7+np_]],float)
        result['statistics']=values[:,:k];result['rows']=values[:,k:].astype(int)
        offset=7+np_
        if nc:
            _,nn,nz,rank,dd=lines[offset].split()
            assert int(nn)==n and int(dd)==d
            result['nuisance_rank']=int(rank)
            shapes=[(n,d),(d,p),(d,q),(p,k),(q,k),(p,k),(q,k),(n,k),(n,k)]
            for key,line,shape in zip(('basis','x','y','xweight','yweight','xloading','yloading','xs','ys'),lines[offset+1:],shapes):
                result[key]=np.array(line.split(),float).reshape(shape)
            offset+=10
        assert lines[offset]==f'clusters {g} {members} {nc} {g-nc}'
        result['dropped']=np.array(lines[offset+1].split(),int)
    return result


def audit(binary, report=None, baseline=None):
    """Compare all reference tails and flags; exercise bad maps/designs and replay."""
    records=[]
    for f in fixtures():
        expected=expected_case(f)
        c=f['C'] if f['partial'] else None
        rows=expected['Pset'].T-1
        actual=driver_fit(binary,f['X'],f['Y'],c,f['members'],f['dropped'],exact=True,
                          px=f['px'],py=f['py'],rows=rows)
        for key in ('rho','statistics'):
            assert_allclose(actual[key],expected[key],rtol=RTOL,atol=ATOL,err_msg=f['name']+key)
        for key,ref in (('count','count'),('p','p'),('p_fwer','pfwer'),('test_flags','flags')):
            assert_array_equal(actual[key],expected[ref],err_msg=f['name']+key)
        if c is not None:
            geometry=theil_clusters(c,f['members'],f['dropped'])
            assert_array_equal(actual['dropped'],geometry['dropped'])
            assert_allclose(actual['basis'],expected['Q'],rtol=RTOL,atol=ATOL)
            d=actual['basis'].shape[1]
            for key,raw in (('x',f['X']),('y',f['Y'])):
                centered=raw-raw.mean(0)
                coordinates=expected['Q'].T@centered
                explained=np.linalg.norm(coordinates,axis=0)<=1e-10*np.linalg.norm(centered,axis=0)
                coordinates[:,explained]=0
                assert_allclose(actual[key],coordinates,rtol=RTOL,atol=ATOL)
                scores=actual[key+'s']
                assert_allclose(scores,expected['Q']@coordinates@actual[key+'weight'],rtol=RTOL,atol=ATOL)
                assert_allclose(scores.T@scores/d,np.eye(actual['k']),rtol=RTOL,atol=ATOL)
                norms=np.linalg.norm(coordinates,axis=0)
                loading=np.full_like(actual[key+'loading'],np.nan)
                valid=norms>0
                loading[valid]=(expected['Q']@coordinates[:,valid]).T@scores/norms[valid,None]/np.sqrt(d)
                assert_allclose(actual[key+'loading'],loading,rtol=RTOL,atol=ATOL)
                assert np.all(actual[key+'weight'][explained]==0)
        elif baseline:
            previous=ordinary_fit(baseline,f['X'],f['Y'],rows=rows,exact=True,px=f['px'],py=f['py'])
            for key in ('rho','statistics','mode_flags','test_flags','count','p','p_fwer'):
                assert_array_equal(previous[key],actual[key])
        # Exercise AFNI's exact whole-block generator independently of fixture maps.
        generated=driver_fit(binary,f['X'],f['Y'],c,f['members'],f['dropped'],exact=True,px=f['px'],py=f['py'])
        assert {tuple(r) for r in generated['rows']}=={tuple(r) for r in rows}
        for key in ('count','p','p_fwer','test_flags'):
            assert_array_equal(generated[key],actual[key])
        records.append(dict(name=f['name'],arrangements=len(rows),
                            max_statistic_error=float(np.max(np.abs(actual['statistics']-expected['statistics'])))))
        print('PASS production restricted reference',f['name'],flush=True)
    for f in (fixtures()[1],fixtures()[5]):
        c=f['C'] if f['partial'] else None
        g=len(f['X'])//f['members'];h=g-(0 if c is None else c.shape[1]);m=f['members']
        rows=whole_cluster_maps(h,m)
        for index,values in ((0,rows[1]),(1,rows[0])):
            bad=rows.copy();bad[index]=values
            driver_fit(binary,f['X'],f['Y'],c,m,rows=bad,exact=True,good=False)
        for first,second in ((0,1),(0,m+1)):
            bad=rows.copy();bad[1,first],bad[1,second]=bad[1,second],bad[1,first]
            driver_fit(binary,f['X'],f['Y'],c,m,rows=bad,exact=True,good=False)
        driver_fit(binary,f['X'],f['Y'],c,m,rows=rows[:-1],exact=True,good=False)
        # Monte Carlo permits repeated identity; its counts include each draw.
        repeat=np.tile(np.arange(h*m),(3,1))
        repeated=driver_fit(binary,f['X'],f['Y'],c,m,rows=repeat)
        assert_array_equal(repeated['count'],3);assert_array_equal(repeated['p'],1)
        generated=driver_fit(binary,f['X'],f['Y'],c,m,draws=9,seed=29)
        replay=driver_fit(binary,f['X'],f['Y'],c,m,rows=generated['rows'],exact=generated['is_exact'])
        for key in ('statistics','count','p','p_fwer'):assert_array_equal(generated[key],replay[key])
    f=fixtures()[5];c=f['C'];m=f['members']
    for bad in (np.column_stack((c,c[:,1])),c*np.nan,np.zeros_like(c)):
        driver_fit(binary,f['X'],f['Y'],bad,m,good=False)
    driver_fit(binary,f['X'],f['Y'],c,m,dropped=[0,0],good=False)
    driver_fit(binary,f['X']*np.nan,f['Y'],c,m,good=False)
    driver_fit(binary,np.ones_like(f['X']),f['Y'],c,m,good=False)
    result=dict(driver=str(binary),fixtures=records,passed=True)
    if report:report.write_text(json.dumps(result,indent=2)+'\n')
    print('PASS cluster map/design rejection, Monte Carlo identity and replay',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--driver',type=Path,required=True)
    parser.add_argument('--baseline',type=Path)
    parser.add_argument('--report',type=Path)
    args=parser.parse_args()
    audit(args.driver.resolve(strict=True),args.report,args.baseline.resolve(strict=True) if args.baseline else None)
