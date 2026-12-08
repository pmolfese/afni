#!/usr/bin/env python3
"""Sequential CCA CLI: independent null tables, replay, gating and undefined tests."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from test_cli import run, table, write_matrix
from test_cca_inference import fixtures, oracle, RTOL, ATOL


def audit(binary, root):
    """Use only explicit rebuilt executables and synthetic masked volumes."""
    serial=0
    def inputs(x,y,groups=None,subjects=None,conditions=None):
        x,y=np.asarray(x,np.float32),np.asarray(y,np.float32)
        full=np.zeros((len(x),24),np.float32);full[:,:x.shape[1]]=x
        write_matrix(root/'input.nii',full)
        write_matrix(root/'mask.nii',np.array([[1]*x.shape[1]+[0]*(24-x.shape[1])],np.int16))
        table(root/'table.txt',root/'input.nii',y,groups=groups,subjects=subjects,conditions=conditions)
        return ['-behav',','.join(f'y{j}' for j in range(y.shape[1])),
                '-mask',root/'mask.nii','-dataTableFile',root/'table.txt']
    for name,x,y,px,py,exact,_ in fixtures():
        serial+=1;stem=root/f'fit{serial}';indices=root/f'maps{serial}.txt'
        base=inputs(x,y)
        opts=(['-cca_pca_x',str(px)] if px else [])+(['-cca_pca_y',str(py)] if py else [])
        generate=['-permute_exact'] if exact else ['-permute','199','-permute_seed','13']
        args=base+opts+['-permute_test',*generate,'-permute_save',indices,'-prefix',str(stem)+'.nii.gz']
        run(binary,args)
        rows=np.array([[int(t)-1 for t in line.split()[2:]] for line in indices.read_text().splitlines() if line.startswith('map ')])
        expected=oracle(x,y,rows,px,py)
        meta=json.loads(Path(str(stem)+'.cca.json').read_text());infer=meta['inference']
        assert infer['method']=='unrestricted_sequential_cca'
        assert infer['n_arrangements']==len(rows) and infer['is_exact']==exact
        for key in ('p_uncorrected','p_fwer'):
            assert_allclose(np.array(infer[key],float),expected['p' if key=='p_uncorrected' else key],rtol=0,atol=0)
        assert_array_equal(infer['test_flags'],expected['test_flags'])
        assert_array_equal(infer['exceedance_counts'],expected['count'])
        summary=np.loadtxt(str(stem)+'.cca_inference.1D',ndmin=2)
        assert_array_equal(summary[:,0],np.arange(len(expected['rho']))+1)
        assert_allclose(summary[:,1],expected['rho'],rtol=RTOL,atol=ATOL)
        assert_allclose(summary[:,2],expected['statistics'][0],rtol=RTOL,atol=ATOL)
        assert_array_equal(summary[:,3],expected['count'])
        assert_allclose(summary[:,4],expected['p'],rtol=0,atol=0)
        assert_allclose(summary[:,5],expected['p_fwer'],rtol=0,atol=0)
        assert_array_equal(summary[:,6],np.isfinite(expected['p']))
        assert_array_equal(summary[:,7],np.isfinite(expected['p_fwer']))
        assert_array_equal(summary[:,8],expected['test_flags'])
        nulls=np.loadtxt(str(stem)+'.cca_permutation.1D',ndmin=2)
        assert_array_equal(nulls[:,0],np.arange(len(rows))+1)
        assert_allclose(nulls[:,1:],expected['statistics'],rtol=RTOL,atol=ATOL)
        replay=root/f'replay{serial}'
        run(binary,base+opts+['-permute_test','-permute_load',indices,'-prefix',str(replay)+'.nii.gz'])
        for suffix in ('.cca_inference.1D','.cca_permutation.1D','.cca_scores.1D'):
            assert Path(str(stem)+suffix).read_bytes()==Path(str(replay)+suffix).read_bytes()
        run(binary,args,good=False,contains='already exists')
        print('PASS CCA CLI inference/replay',name,flush=True)

    x,y=fixtures()[3][1:3];base=inputs(x,y)
    mapping=root/'descriptive-maps.txt';stem=root/'descriptive'
    run(binary,base+['-permute','19','-permute_save',mapping,'-prefix',str(stem)+'.nii.gz'])
    assert json.loads(Path(str(stem)+'.cca.json').read_text())['inference'] is None
    assert mapping.exists() and not Path(str(stem)+'.cca_inference.1D').exists()
    # Inference has its own exchangeability contract; metadata cannot silently
    # turn an unrestricted CCA test into PLSC's within-group/repeated-row scheme.
    for name,kwargs in (
        ('groups',dict(groups=['A']*20+['B']*20)),
        ('repeated',dict(subjects=[f's{i//2}' for i in range(40)],conditions=['c0','c1']*20))):
        stem=root/name;idx=root/(name+'-maps.txt')
        run(binary,inputs(x,y,**kwargs)+['-permute','19','-permute_save',idx,'-permute_test',
                                      '-prefix',str(stem)+'.nii.gz'],good=False,contains='unrestricted')
        assert not idx.exists() and not list(root.glob(name+'.*'))
    base=inputs(x,y)
    # Index/output aliasing, failed replay and unsupported methods fail without output.
    stem=root/'collision'
    run(binary,base+['-permute','19','-permute_save',str(stem)+'.cca_inference.1D','-permute_test',
                    '-prefix',str(stem)+'.nii.gz'],good=False,contains='collid')
    assert not list(root.glob('collision.*'))
    malformed=root/'malformed.txt';malformed.write_text(mapping.read_text()+'trailing\n')
    run(binary,base+['-permute_load',malformed,'-permute_test','-prefix',root/'bad'],good=False,contains='trailing')
    for options in (['-nuisance','Age'],['-cv_fold','Fold'],['-bootstrap','19']):
        run(binary,base+options+['-permute_load',mapping,'-permute_test','-prefix',root/'bad'],good=False)
    print('PASS CCA descriptive mappings, restrictions, collision and replay guards',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin',type=Path,required=True)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='pls-cca-inference-') as folder:
        audit(args.bin.resolve(strict=True),Path(folder))
