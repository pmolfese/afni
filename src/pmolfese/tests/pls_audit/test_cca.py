#!/usr/bin/env python3
"""Classical CCA fit audit: covariance/eigen and full-rank QR/SVD references.

The QR reference independently evaluates the unrestricted fitting equations in
PermCCA's cca helper (commit f08f686c3cf47742320a0707e03effca8b896ebf),
with sqrt(n-1) instead of
sqrt(n) to match AFNI's declared sample-variance convention. This is a translated
fitting-equation comparison, not an execution of MATLAB or permutation inference.
Covariance eigenproblems provide a second algorithm for deficient/wide cases.
"""
import argparse
import json
from pathlib import Path
import struct
import tempfile

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.linalg import eigh, hadamard, qr, solve_triangular, svd
from test_cli import read_map, run, table, write_matrix


# Freeze tolerances before comparisons: double text uses existing audit precision;
# maps round to float32. No inference/calibration threshold is changed here.
RTOL, ATOL = 1e-9, 1e-10


def orient(a, b):
    """Choose a joint sign from the first largest absolute original X weight."""
    signs = np.sign(a[np.argmax(abs(a), axis=0), np.arange(a.shape[1])])
    return a*signs, b*signs


def eigen_reference(x, y, capx=0, capy=0):
    """Solve CCA using feature covariance eigen-whitening, not observation SVD."""
    x, y = x-x.mean(0), y-y.mean(0)
    def whiten(z, cap):
        eigenvalues, vectors = eigh(z.T @ z/(len(z)-1))
        order = np.argsort(eigenvalues)[::-1]
        eigenvalues, vectors = eigenvalues[order], vectors[:, order]
        # Fixtures have a large rank gap. Squaring a singular value loses
        # precision, so use covariance roundoff to exclude exact null spaces.
        rank = np.count_nonzero(eigenvalues > 100*np.finfo(float).eps*eigenvalues[0])
        retained = min(rank, cap) if cap else rank
        return vectors[:, :retained]/np.sqrt(eigenvalues[:retained]), rank
    wx, rx = whiten(x, capx); wy, ry = whiten(y, capy)
    left, rho, right = svd(wx.T @ (x.T @ y/(len(x)-1)) @ wy, full_matrices=False)
    a, b = orient(wx @ left, wy @ right.T)
    return rho, a, b, rx, ry


def qr_reference(x, y):
    """Full-column-rank QR/SVD solution, adjusted to sample-unit score variance."""
    x, y = x-x.mean(0), y-y.mean(0)
    qx, rx, px = qr(x, mode='economic', pivoting=True)
    qy, ry, py = qr(y, mode='economic', pivoting=True)
    left, rho, right = svd(qx.T @ qy, full_matrices=False)
    a, b = np.zeros((x.shape[1], len(rho))), np.zeros((y.shape[1], len(rho)))
    a[px] = solve_triangular(rx, left)*np.sqrt(len(x)-1)
    b[py] = solve_triangular(ry, right.T)*np.sqrt(len(x)-1)
    a, b = orient(a, b)
    return rho, a, b


def audit(binary, root):
    """Exercise numerical fits, serialization, unsupported options and file guards."""
    rng = np.random.default_rng(2026120208)
    serial = 0
    def invoke(x, y, options=(), good=True, groups=None, subjects=None, conditions=None):
        nonlocal serial
        serial += 1
        x, y = np.asarray(x, np.float32), np.asarray(y, np.float32)
        n, p = x.shape
        assert p <= 24
        stem = root/f'cca{serial}'
        brain, mask, design = root/'input.nii', root/'mask.nii', root/'table.txt'
        full = np.zeros((n, 24), np.float32); full[:, :p] = x
        write_matrix(brain, full)
        write_matrix(mask, np.array([[1]*p+[0]*(24-p)], np.int16))
        table(design, brain, y, groups=groups, subjects=subjects, conditions=conditions)
        args = ['-behav', ','.join(f'y{j}' for j in range(y.shape[1])),
                '-dataTableFile', design, '-mask', mask, '-prefix', str(stem)+'.nii.gz', *options]
        result = run(binary, args, good=good)
        if not good:
            assert not list(root.glob(stem.name+'.*'))
            return None
        return stem, json.loads(Path(str(stem)+'.cca.json').read_text()), args, result

    scenarios = []
    for n,p,q in ((36,6,3),(36,3,6),(20,1,1)):
        x = rng.normal(size=(n,p)).astype(np.float32)
        y = (x @ rng.normal(size=(p,q)) + rng.normal(size=(n,q))).astype(np.float32)
        scenarios.append((f'full-{p}-{q}',x,y,0,0,True))
    x = rng.normal(size=(40,3)).astype(np.float32)
    y = rng.normal(size=(40,2)).astype(np.float32)
    scenarios.append(('deficient',np.column_stack((x,x[:,0],np.ones(40))),
                      np.column_stack((y,y[:,1],np.ones(40))),0,0,False))
    x = rng.normal(size=(9,15)).astype(np.float32); y = rng.normal(size=(9,4)).astype(np.float32)
    scenarios.extend([('wide-saturated',x,y,0,0,False),('wide-pca',x,y,3,2,False)])
    x = rng.normal(size=(40,8)).astype(np.float32); y = rng.normal(size=(40,5)).astype(np.float32)
    scenarios.extend([('pca',x,y,4,3,False),('excess-cap',x,y,99,99,True)])
    # Exactly centered, mutually orthogonal binary columns: ties and zeros.
    h = np.array([[-1,-1,-1],[-1,-1,1],[-1,1,-1],[-1,1,1],
                  [1,-1,-1],[1,-1,1],[1,1,-1],[1,1,1]], np.float32)
    scenarios.extend([('tied',h[:,:2],h[:,:2],0,0,True),('zero',h[:,:2],h[:,2:],0,0,False)])
    basis=hadamard(8)[:,1:5].astype(float)
    near=np.array([.8,.8000005])
    near_y=basis[:,:2]*near+basis[:,2:]*np.sqrt(1-near**2)
    scenarios.append(('near-tied',basis[:,:2],near_y,0,0,True))
    for name, x, y, capx, capy, fullrank in scenarios:
        x,y = x.astype(np.float32).astype(float), y.astype(np.float32).astype(float)
        opts = (['-cca_pca_x',str(capx)] if capx else [])+(['-cca_pca_y',str(capy)] if capy else [])
        stem, meta, args, result = invoke(x,y,opts)
        rho,a,b,rx,ry = eigen_reference(x,y,capx,capy)
        k = len(rho); n,p = x.shape; q = y.shape[1]
        assert meta['inference'] is None and meta['method']=='cca'
        assert (meta['rank_x'],meta['rank_y'])==(rx,ry)
        assert meta['pca_x_requested']==capx and meta['pca_y_requested']==capy
        forced=max(0,meta['retained_x']+meta['retained_y']-(n-1))
        assert meta['forced_unit_correlations']==forced
        if forced: assert 'structural' in result.stderr
        assert_allclose(meta['rho'],rho,rtol=RTOL,atol=ATOL)
        ax=np.array(meta['x_weights']).reshape(p,k); by=np.array(meta['y_weights']).reshape(q,k)
        assert_allclose(meta['x_mean'],x.mean(0),rtol=RTOL,atol=ATOL)
        assert_allclose(meta['y_mean'],y.mean(0),rtol=RTOL,atol=ATOL)
        expected_flags=(rho<=1e-10).astype(int)
        for i in range(k):
            if any(abs(rho[i]-rho[j])<=1e-6 for j in range(k) if i!=j): expected_flags[i]|=2
        assert_array_equal(meta['mode_flags'],expected_flags)
        good=expected_flags==0
        assert_allclose(ax[:,good],a[:,good],rtol=RTOL,atol=ATOL)
        assert_allclose(by[:,good],b[:,good],rtol=RTOL,atol=ATOL)
        # Tied nonzero directions are bases: compare invariant weighted projectors.
        tied=expected_flags==2
        if tied.any():
            assert_allclose(ax[:,tied]@ax[:,tied].T,a[:,tied]@a[:,tied].T,rtol=RTOL,atol=ATOL)
            assert_allclose(by[:,tied]@by[:,tied].T,b[:,tied]@b[:,tied].T,rtol=RTOL,atol=ATOL)
        scores=np.loadtxt(str(stem)+'.cca_scores.1D',ndmin=2)
        assert_array_equal(scores[:,0],np.arange(n)+1)
        xs,ys=scores[:,1:1+k],scores[:,1+k:]
        assert_allclose(xs,(x-x.mean(0))@ax,rtol=RTOL,atol=ATOL)
        assert_allclose(ys,(y-y.mean(0))@by,rtol=RTOL,atol=ATOL)
        assert_allclose(xs.T@xs/(n-1),np.eye(k),rtol=RTOL,atol=ATOL)
        assert_allclose(ys.T@ys/(n-1),np.eye(k),rtol=RTOL,atol=ATOL)
        assert_allclose(xs.T@ys/(n-1),np.diag(rho),rtol=RTOL,atol=ATOL)
        for block,score,key in ((x,xs,'x'),(y,ys,'y')):
            with np.errstate(invalid='ignore',divide='ignore'):
                loading=((block-block.mean(0)).T@score)/(n-1)/block.std(0,ddof=1)[:,None]
            actual=np.array(meta[key+'_loadings'],dtype=float).reshape(-1,k)
            assert_allclose(actual,loading,rtol=RTOL,atol=ATOL)
        if fullrank:
            rr,qa,qb=qr_reference(x,y)
            assert_allclose(rr,rho,rtol=RTOL,atol=ATOL)
            assert_allclose(ax[:,good],qa[:,good],rtol=RTOL,atol=ATOL)
            assert_allclose(by[:,good],qb[:,good],rtol=RTOL,atol=ATOL)
        values,header=read_map(str(stem)+'.cca_weight.nii.gz')
        assert_allclose(values[:p],ax,rtol=2e-7,atol=2e-7)
        assert not values[p:].any()
        assert struct.unpack_from('<h',header,68)[0]==0
        assert b'CCA1_weight' in header
        _,original=read_map(root/'input.nii')
        assert_array_equal(struct.unpack_from('<12f',header,280),struct.unpack_from('<12f',original,280))
        assert_array_equal(struct.unpack_from('<3h',header,42),struct.unpack_from('<3h',original,42))
        loads=np.array(meta['x_loadings'],float).reshape(p,k)
        assert_allclose(read_map(str(stem)+'.cca_loading.nii.gz')[0][:p],np.nan_to_num(loads),rtol=2e-7,atol=2e-7)
        assert_array_equal(read_map(str(stem)+'.cca_loading_valid.nii.gz')[0][:p],np.isfinite(loads))
        assert_array_equal(meta['feature_voxel_indices'],np.arange(p))
        yy=np.loadtxt(str(stem)+'.cca_y.1D',ndmin=2)
        assert_allclose(yy[:,2],by.ravel(),rtol=RTOL,atol=ATOL)
        assert_allclose(yy[:,3],np.array(meta['y_loadings'],float),rtol=RTOL,atol=ATOL)
        assert_array_equal(yy[:,4],np.isfinite(yy[:,3]))
        # Deterministic repeated fits and no-overwrite of existing outputs.
        _,second,_,_=invoke(x,y,opts)
        assert_array_equal(second['x_weights'],meta['x_weights'])
        assert_array_equal(second['y_weights'],meta['y_weights'])
        run(binary,args,good=False,contains='already exists')
        print('PASS CCA',name)

    x,y=scenarios[0][1:3]
    rejected=[['-normalization','covariance'],['-cv_fold','Fold'],['-split_half','Half'],
              ['-bootstrap','2'],['-bootstrap_load','missing'],['-bootstrap_seed','1'],
              ['-bootstrap_gap_tol','.01'],['-bootstrap_interval','nested'],['-bootstrap_inner','3'],
              ['-permute_test'],['-permute','2'],['-permute_exact'],['-permute_save','never'],
              ['-permute_load','missing'],['-pls_components','2'],['-reg_tol','.001'],
              ['-cca_pca_x','0'],['-cca_pca_y','-1'],['-cca_pca_x','1.5'],['-rank_tol','nan']]
    for options in rejected: invoke(x,y,options,good=False)
    invoke(np.ones_like(x),y,good=False)
    invoke(x,np.ones_like(y),good=False)
    invoke(h,h,['-cca_pca_x','1'],good=False)
    invoke(h,h,['-cca_pca_y','2'],good=False)
    # AFNI's NIfTI loader repairs nonfinite file values before the frontend.
    # Test that established loader convention explicitly; the shared C API's
    # direct nonfinite rejection is covered by test_cca.c.
    bad=x.copy(); bad[0,0]=np.nan
    _,repaired,_,_=invoke(bad,y)
    bad[0,0]=0
    _,zeroed,_,_=invoke(bad,y)
    assert_array_equal(repaired['x_weights'],zeroed['x_weights'])
    bady=y.copy(); bady[0,0]=np.nan; invoke(x,bady,good=False)
    # Group labels cannot silently cause within-cell fitting.
    _,pooled,_,_=invoke(x,y)
    _,grouped,_,_=invoke(x,y,groups=['A']*(len(x)//2)+['B']*(len(x)//2))
    assert_array_equal(pooled['x_weights'],grouped['x_weights'])
    # Explicit rank cutoff on well-separated singular values, not eigen roundoff.
    scale=h*np.array([8,2,.25])
    _,ranked,_,_=invoke(scale,h,['-rank_tol','.1'])
    assert ranked['rank_x']==2 and ranked['rank_y']==3
    # CCA options cannot silently affect existing estimators.
    args=['-method','pls','-mode','behavior','-cca_pca_x','2']
    run(binary,args,good=False,contains='only classical CCA')
    args[1]='plsr';run(binary,args,good=False,contains='only classical CCA')
    print('PASS CCA option, rank, degeneracy, pooling and output contracts')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin',type=Path,required=True)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='pls-cca-') as folder:
        audit(args.bin.resolve(strict=True),Path(folder))
