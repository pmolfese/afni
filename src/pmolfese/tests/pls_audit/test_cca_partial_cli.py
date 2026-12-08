#!/usr/bin/env python3
"""Partial CCA CLI: residual inference, score/map semantics, and strict replay."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from test_cli import run, table, write_matrix, read_map
from test_cca_partial import fixtures, residualize, retained, oracle, RTOL, ATOL


def inputs(root,x,y,z,**kwargs):
    """Write small masked volumes and numeric response/nuisance table columns."""
    x,y,z=(np.asarray(a,np.float32) for a in (x,y,z))
    full=np.zeros((len(x),24),np.float32);full[:,:x.shape[1]]=x
    write_matrix(root/'input.nii',full)
    write_matrix(root/'mask.nii',np.array([[1]*x.shape[1]+[0]*(24-x.shape[1])],np.int16))
    table(root/'table.txt',root/'input.nii',np.column_stack((y,z)),**kwargs)
    return ['-behav',','.join(f'y{j}' for j in range(y.shape[1])),
            '-nuisance',','.join(f'y{j+y.shape[1]}' for j in range(z.shape[1])),
            '-mask',root/'mask.nii','-dataTableFile',root/'table.txt']


def audit(binary,root):
    """Validate every serialized null statistic against independent residual QR fits."""
    for serial,(name,x,y,z,px,py,exact,_) in enumerate(fixtures()):
        stem=root/f'fit{serial}';idx=root/f'maps{serial}.txt';base=inputs(root,x,y,z)
        opts=(['-cca_pca_x',str(px)] if px else [])+(['-cca_pca_y',str(py)] if py else [])
        generate=['-permute_exact'] if exact else ['-permute','199','-permute_seed','13']
        run(binary,base+opts+['-permute_test',*generate,'-permute_save',idx,'-prefix',str(stem)+'.nii.gz'])
        lines=idx.read_text().splitlines()
        assert lines[0].startswith('3dPLS_CCA_RESIDUAL 1 residual ')
        rows=np.array([[int(v)-1 for v in l.split()[2:]] for l in lines if l.startswith('map ')])
        basis=np.array([[float(v) for v in l.split()[2:]] for l in lines if l.startswith('basis_row ')])
        xr,projector,rank=residualize(x,z);yr,_,_=residualize(y,z);d=len(x)-rank
        assert rows.shape[1]==d and basis.shape==(len(x),d)
        assert_allclose(basis@basis.T,projector,rtol=RTOL,atol=ATOL)
        ref=oracle(retained(basis.T@xr,px),retained(basis.T@yr,py),rows)
        meta=json.loads(Path(str(stem)+'.cca.json').read_text());inf=meta['inference'];k=meta['components']
        assert meta['n']==len(x) and len(meta['inputs'])==len(x) and meta['covariance_denominator']==d
        assert meta['nuisance']['rank_including_intercept']==rank
        assert meta['nuisance']['residual_dimension']==d
        assert meta['nuisance']['permutation_axis']=='residual_coordinates'
        assert meta['permutation']['exchangeability']=='unrestricted residual coordinates'
        for key,other in (('p_uncorrected','p'),('p_fwer','p_fwer'),('exceedance_counts','count'),('test_flags','test_flags')):
            assert_allclose(np.array(inf[key],float),ref[other],rtol=0,atol=0)
        assert_allclose(np.loadtxt(str(stem)+'.cca_permutation.1D')[:,1:],ref['statistics'],rtol=RTOL,atol=ATOL)
        summary=np.loadtxt(str(stem)+'.cca_inference.1D',ndmin=2)
        assert_array_equal(summary[:,6],np.isfinite(ref['p']))
        assert_array_equal(summary[:,7],np.isfinite(ref['p_fwer']))
        scores=np.loadtxt(str(stem)+'.cca_scores.1D')[:,1:]
        for block,res,score in (('x',xr,scores[:,:k]),('y',yr,scores[:,k:])):
            weights=np.array(meta[block+'_weights']).reshape(-1,k)
            assert_allclose(score,res@weights,rtol=RTOL,atol=ATOL)
            assert_allclose(score.T@score/d,np.eye(k),rtol=RTOL,atol=ATOL)
        weight,header=read_map(str(stem)+'.cca_weight.nii.gz')
        assert_allclose(weight[:x.shape[1]],np.array(meta['x_weights']).reshape(-1,k),rtol=2e-7,atol=2e-7)
        valid,_=read_map(str(stem)+'.cca_loading_valid.nii.gz')
        assert_array_equal(valid[:x.shape[1]],np.isfinite(np.array(meta['x_loadings'],float).reshape(-1,k)))
        replay=root/f'replay{serial}'
        run(binary,base+opts+['-permute_test','-permute_load',idx,'-prefix',str(replay)+'.nii.gz'])
        for suffix in ('.cca_inference.1D','.cca_permutation.1D','.cca_scores.1D'):
            assert Path(str(stem)+suffix).read_bytes()==Path(str(replay)+suffix).read_bytes()
        print('PASS partial CCA CLI',name,flush=True)
    _,x,y,z,*_=fixtures()[2];base=inputs(root,x,y,z);idx=root/'maps2.txt'
    # Design/basis text and generator metadata are binding, including subtle edits.
    lines=idx.read_text().splitlines()
    for name,prefix,column in (('basis','basis_row ',2),('map','map ',2),('value','row ',5)):
        changed=lines.copy();i=next(i for i,l in enumerate(lines) if l.startswith(prefix))
        fields=changed[i].split();fields[column]=str(float(fields[column])+1);changed[i]=' '.join(fields)
        bad=root/(name+'.idx');bad.write_text('\n'.join(changed)+'\n')
        run(binary,base+['-permute_load',bad,'-permute_test','-prefix',root/('bad-'+name)],good=False,contains='replay differs')
    bad=root/'trailing.idx';bad.write_text(idx.read_text()+'extra\n')
    run(binary,base+['-permute_load',bad,'-prefix',root/'bad-trail'],good=False,contains='trailing')
    for name,kwargs in (('group',dict(groups=['A']*20+['B']*20)),
                        ('repeat',dict(subjects=[f's{i//2}' for i in range(40)],conditions=['a','b']*20))):
        run(binary,inputs(root,x,y,z,**kwargs)+['-prefix',root/('bad-'+name)],good=False,contains='independent')
    base=inputs(root,x,y,z)
    # Both directions of subject/residual stream confusion are rejected.
    ordinary=base.copy();i=ordinary.index('-nuisance');del ordinary[i:i+2]
    run(binary,ordinary+['-permute_load',idx,'-prefix',root/'bad-axis'],good=False,contains='header')
    plain=root/'plain.idx'
    run(binary,ordinary+['-permute','19','-permute_save',plain,'-prefix',root/'ordinary'])
    run(binary,base+['-permute_load',plain,'-prefix',root/'bad-plain'],good=False,contains='header')
    changed=z.copy();changed[0,0]+=1
    run(binary,inputs(root,x,y,changed)+['-permute_load',idx,'-prefix',root/'bad-design'],good=False,contains='replay differs')
    base=inputs(root,x,y,z)
    run(binary,base+['-permute','19','-permute_save',root/'collision.cca.json','-prefix',root/'collision'],good=False,contains='collid')
    for options in (['-nuisance','missing'],['-nuisance','y3,y3'],['-rank_tol','nan']):
        run(binary,ordinary+options+['-prefix',root/'bad-option'],good=False)
    run(binary,base+['-prefix',root/'descriptive'])
    meta=json.loads((root/'descriptive.cca.json').read_text());assert meta['inference'] is None
    assert not (root/'descriptive.cca_inference.1D').exists()
    assert not list(root.glob('bad-*.cca*')) and not list(root.glob('collision.*'))
    helptext=run(binary,['-help']).stdout
    for phrase in ('-nuisance','NEVER residualized subject rows','closure','residual dimension','Gaussian'):
        assert phrase in helptext
    print('PASS residual replay binding, restrictions, collision, descriptive fitting and help',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--bin',type=Path,required=True)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='pls-cca-partial-') as folder:
        audit(args.bin.resolve(strict=True),Path(folder))
