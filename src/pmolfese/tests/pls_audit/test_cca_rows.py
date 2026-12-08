#!/usr/bin/env python3
"""M8d table/volume alignment and strict replay before any command options.

Uses explicit developer binaries, real sample-set and mask extraction, the
frozen restricted numerical fixtures, and subprocess rejection checks. Negative
cases must fail before an inference output exists. No calibration is retuned.
"""
import argparse
import copy
import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from test_cli import write_matrix
from test_cca_restricted import fixtures
from test_cca_restricted_production import driver_fit


def audit(binary, numeric, root):
    """Check canonical numerics, restored scores, and mismatched identity/design/maps."""
    fixture=next(f for f in fixtures() if f['name']=='partial-x-wide')
    x=fixture['X'].astype(np.float32);y=fixture['Y'].astype(np.float32);c=fixture['C']
    assert x.shape==(12,3) and y.shape==(12,2) and c.shape==(6,2)
    volume=np.zeros((12,24),np.float32);volume[:,:3]=x;volume[:,3]=x[:,0]*2
    write_matrix(root/'input.nii',volume)
    write_matrix(root/'mask.nii',np.array([[1,1,1]+[0]*21],np.int16))
    header=['Subj','ID','Cluster','Role','Age','AgeCopy','y0','y1','InputFile']
    base=[[f's{i}',f'ID % é {i}',f'C{i//2}',('left role','right%role')[i%2],
           repr(float(c[i//2,1])),repr(float(c[i//2,1])),str(y[i,0]),str(y[i,1]),f'{root}/input.nii[{i}]'] for i in range(12)]
    def table(rows,columns=header):
        path=root/'table.txt'
        with path.open('w') as fp:csv.writer(fp,delimiter=' ',lineterminator='\n').writerows([columns,*rows])
        return path
    checks=[];serial=0
    def run(rows=base,nc=2,operation='save',replay=None,good=True,selector='explicit',order='normal',
            px=0,tol='1e-10',view='normal',draws=0,seed=0,exact=1,columns=header,name=''):
        nonlocal serial
        serial+=1
        out=root/f'out{serial}.json';idx=root/f'out{serial}.idx' if replay is None else replay
        command=[binary,table(rows,columns),root/'mask.nii',out,operation,idx,nc,draws,seed,exact,selector,order,px,tol,view]
        proc=subprocess.run(list(map(str,command)),capture_output=True,text=True,
                            env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',
                                     VECLIB_MAXIMUM_THREADS='1',AFNI_VERSION_CHECK='NO'))
        assert (proc.returncode==0)==good,(name,command,proc.stdout,proc.stderr)
        assert 'runtime error:' not in proc.stderr and 'ERROR: AddressSanitizer' not in proc.stderr,proc.stderr
        if not good:
            if operation=='load':
                assert any(reason in proc.stderr for reason in
                           ('replay differs','replay header','recorded draws','recorded seed',
                            'generation request','trailing/unreadable replay')), (name,proc.stderr)
            assert not out.exists(),name
            checks.append(name)
            return
        return json.loads(out.read_text()),idx
    # The same canonical fit is recovered from arbitrary source-table ordering.
    shuffle=np.array([9,2,5,0,11,7,4,10,1,8,3,6])
    positive=[]
    for nc in (0,1,2):
        selector='explicit' if nc else 'auto'
        result,idx=run(nc=nc,selector=selector)
        maps=np.array([[int(v)-1 for v in line.split()[2:]] for line in idx.read_text().splitlines() if line.startswith('map ')])
        expected=driver_fit(numeric,x,y,c[:,:nc] if nc else None,2,
                            [0,5][:nc] if nc else None,rows=maps,exact=True)
        # Fits may come from different compilers (notably the ASan build).
        # Keep the frozen reference tolerances; probabilities remain exact.
        assert_allclose(result['rho'],expected['rho'],rtol=1e-9,atol=1e-10)
        for key,ref in [('p','p'),('pfwer','p_fwer')]:
            assert_array_equal(result[key],expected[ref])
        assert_allclose(np.array(result['statistics']).reshape(expected['statistics'].shape),expected['statistics'],rtol=1e-9,atol=1e-10)
        if nc:
            assert_array_equal(np.array(result['c']).reshape(6,nc),c[:,:nc])
            assert_allclose(np.array(result['xs']).reshape(12,2),expected['xs'],rtol=1e-9,atol=1e-10)
            assert_allclose(np.array(result['ys']).reshape(12,2),expected['ys'],rtol=1e-9,atol=1e-10)
        replay,_=run(nc=nc,selector=selector,operation='load',replay=idx)
        assert replay==result
        reordered,reordered_idx=run(rows=[base[i] for i in shuffle],nc=nc,selector=selector)
        assert_array_equal(reordered['row_of'],np.argsort(shuffle))
        for key in ('rho','p','pfwer','statistics','c'):assert_array_equal(result[key],reordered[key])
        for key in ('xs','ys'):
            assert_array_equal(np.array(reordered[key]).reshape(12,2),np.array(result[key]).reshape(12,2)[shuffle])
        # Nonidentity ss->table_row, independent of actual metadata table order.
        view,_=run(nc=nc,selector=selector,view='reverse')
        assert_array_equal(view['row_of'],np.arange(12)[::-1])
        assert_array_equal(np.array(view['xs']).reshape(12,2),np.array(result['xs']).reshape(12,2)[::-1])
        run(rows=[base[i] for i in shuffle],nc=nc,selector=selector,operation='load',replay=idx,
            good=False,name=f'original-order-binding-{nc}')
        run(nc=nc,selector=selector,view='reverse',operation='load',replay=idx,good=False,name=f'table-row-binding-{nc}')
        positive.append(dict(nc=nc,arrangements=result['nperm'],passed=True))
    # Monte Carlo, repeated deterministic generation, auto-exact and selector freeze.
    mc,mc_idx=run(draws=9,seed=29,exact=0)
    again,again_idx=run(draws=9,seed=29,exact=0)
    assert mc==again and mc_idx.read_bytes()==again_idx.read_bytes()
    assert mc['nperm']==10 and mc['exact']==0
    assert run(operation='load',replay=mc_idx)[0]==mc
    auto,_=run(draws=30,seed=29,exact=0);assert auto['nperm']==24 and auto['exact']==1
    selected,selected_idx=run(selector='auto')
    assert run(selector='auto',operation='load',replay=selected_idx)[0]==selected
    shuffled_auto,_=run(rows=[base[i] for i in shuffle],selector='auto')
    for key in ('rho','p','pfwer','statistics','c'):
        assert_array_equal(shuffled_auto[key],selected[key])
    for key in ('xs','ys'):
        assert_array_equal(np.array(shuffled_auto[key]).reshape(12,2),
                           np.array(selected[key]).reshape(12,2)[shuffle])
    result,idx=run();original=idx.read_text()
    # Equivalent C spaces are still different declared models and must not replay.
    changed=copy.deepcopy(base)
    for row in changed:row[4]=str(float(row[4])+10)
    run(rows=changed,operation='load',replay=idx,good=False,name='raw-C-binding-same-space')
    for setting in [dict(selector='alternate'),dict(selector='auto'),dict(order='roles'),
                    dict(order='clusters'),dict(px=1),dict(tol='2e-10'),dict(nc=1),dict(nc=0,selector='auto')]:
        run(**setting,operation='load',replay=idx,good=False,name='fit-binding-'+str(setting))
    # Tiny within-cluster differences that round to the SAME float are rejected.
    changed=copy.deepcopy(base);changed[1][4]=repr(float(changed[0][4])+1e-12)
    assert np.float32(changed[0][4])==np.float32(changed[1][4])
    run(rows=changed,good=False,name='within-cluster-double-difference')
    invalid=[]
    for label,column,value in [('duplicate-cell',3,'left role'),('unknown-role',3,'other'),
                               ('unknown-cluster',2,'C99'),('nonfinite-C',4,'nan'),
                               ('nonnumeric-C',4,'12abc'),('overflow-C',4,'1e999'),
                               ('empty-C',4,''),('empty-role',3,'')]:
        changed=copy.deepcopy(base);changed[1][column]=value;invalid.append((label,changed))
    changed=copy.deepcopy(base);changed[1][1]=changed[0][1];invalid.append(('duplicate-row-ID',changed))
    changed=copy.deepcopy(base);changed[1][1]='';invalid.append(('empty-row-ID',changed))
    invalid.extend([('missing-member',base[:-1]),('extra-member',base+[base[0]])])
    for name,rows in invalid:run(rows=rows,good=False,name=name)
    run(order='duplicate',good=False,name='duplicate-declared-role')
    run(order='duplicate-clusters',good=False,name='duplicate-declared-cluster')
    run(order='duplicate-features',good=False,name='duplicate-feature-identity')
    run(view='duplicate-row',good=False,name='duplicate-metadata-row')
    renamed=header.copy();renamed[3]='OtherRole'
    run(columns=renamed,good=False,name='missing-role-column')
    renamed=header.copy();renamed[4]='OtherAge'
    run(columns=renamed,good=False,name='missing-covariate-column')
    run(nc=3,selector='auto',good=False,name='redundant-C')
    for label,column,value in [('row-ID',1,'different-ID'),('subject-ID',0,'different-subject'),('source-brick',8,f'{root}/input.nii[3]')]:
        changed=copy.deepcopy(base);changed[0][column]=value
        run(rows=changed,operation='load',replay=idx,good=False,name=label+'-binding')
    # Exercise source path and feature identity binding with unchanged data values.
    (root/'copy.nii').write_bytes((root/'input.nii').read_bytes())
    changed=copy.deepcopy(base)
    for row in changed:row[8]=row[8].replace('input.nii','copy.nii')
    run(rows=changed,operation='load',replay=idx,good=False,name='dataset-path-binding')
    write_matrix(root/'mask.nii',np.array([[0,1,1,1]+[0]*20],np.int16))
    run(operation='load',replay=idx,good=False,name='feature-identity-binding')
    write_matrix(root/'mask.nii',np.array([[1,1,1]+[0]*21],np.int16))
    for controls in [dict(draws=0,exact=0),dict(draws=-1),dict(seed=-1),
                     dict(draws=1),dict(seed=1),dict(draws=2147483647,exact=0)]:
        run(**controls,good=False,name='generation-bounds-'+str(controls))
    # Malformed protocol/metadata/maps must fail before producing inference output.
    def replace_line(tag,transform):
        lines=original.splitlines(keepends=True)
        at=next(i for i,line in enumerate(lines) if line.startswith(tag))
        lines[at]=transform(lines[at]);return ''.join(lines)
    def alter_last(line):
        tokens=line.split();tokens[-1]=str(float(tokens[-1])+0.01)
        return ' '.join(tokens)+'\n'
    mutations={
        'legacy-format':original.replace('3dCCA_CLUSTERS','3dPLS_CCA_RESIDUAL',1),
        'version':original.replace('CLUSTERS 1','CLUSTERS 9',1),
        'axis':original.replace('1 theil','1 ordinary',1),
        'engine':original.replace('afni-perm-v1','afni-perm-v9',1),
        'header-overflow':original.replace('exact 0 0','auto 2147483647 1',1),
        'header-fraction':original.replace('exact 0 0','auto 1.5 1',1),
        'header-extra':original.replace('exact 0 0\n','exact 0 0 extra\n',1),
        'exact-with-seed':original.replace('exact 0 0','exact 0 1',1),
        'basis-algorithm':original.replace('theil_cluster_spd_v1','other_basis',1),
        'basis-element':replace_line('basis_row ',alter_last),
        'normalized-design':replace_line('design ',alter_last),
        'selector':replace_line('dropped ',lambda line:'dropped 1 5\n'),
        'retained':replace_line('retained ',lambda line:'retained 1 2 3 4\n'),
        'role-map':replace_line('map 2 ',lambda line:'map 2 2 1 3 4 5 6 7 8\n'),
        'duplicate-map':replace_line('map 2 ',lambda line:'map 2 1 2 3 4 5 6 7 8\n'),
        'nonidentity-first':replace_line('map 1 ',lambda line:'map 1 3 4 1 2 5 6 7 8\n'),
        'out-of-range-map':replace_line('map 2 ',lambda line:'map 2 99 2 3 4 5 6 7 8\n'),
        'sampling-count':replace_line('sampling ',lambda line:'sampling exact 23 24\n'),
        'encoding':original.replace('%25','%',1),
        'truncated':original[:-20], 'trailing':original+'extra\n', 'empty':'',
    }
    for name,text in mutations.items():
        corrupted=root/'corrupted.idx';corrupted.write_text(text)
        run(operation='load',replay=corrupted,good=False,name=name)
    report=dict(positive=positive,negative_checks=checks,passed=True,
                driver=str(binary),numeric_driver=str(numeric))
    print(json.dumps(report,indent=2))
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--driver',type=Path,required=True)
    parser.add_argument('--numeric-driver',type=Path,required=True)
    parser.add_argument('--report',type=Path)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='cca-rows-') as directory:
        report=audit(args.driver.resolve(strict=True),args.numeric_driver.resolve(strict=True),Path(directory))
    if args.report:args.report.write_text(json.dumps(report,indent=2)+'\n')
