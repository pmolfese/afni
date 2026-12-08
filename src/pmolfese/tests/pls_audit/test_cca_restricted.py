#!/usr/bin/env python3
"""M8d reference-only contract for equal-size, role-preserving cluster shuffles.

No production CCA binary is exercised or enabled. Run with --out DIRECTORY to
write deterministic exact fixtures, an audit report and optional MATLAB results.
See the M8d contract in 3dCCA_PLAN.md for assumptions and the restricted nuisance
scope. The existing unrestricted/residual sequential oracles are reused; Theil
geometry is checked independently through full-design and Kronecker projectors.
"""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.io import savemat
from scipy.linalg import eigh, null_space, svd
import scipy

from test_cca_inference import ATOL, RTOL, PIN, oracle as ordinary_oracle
from test_cca_partial import oracle as residual_oracle

REFERENCE_SHA = '61902bc80dcc0e30a28301db251a721f2a4475ff0c8c8ae917aa55501a77ad60'
RANK_TOL = 1e-10
SEED = 2026120608
EXACT_LIMIT = 200000


def finite_matrix(value):
    """Copy a finite real two-dimensional matrix; reject invalid reference input."""
    value = np.asarray(value, dtype=float)
    if value.ndim != 2 or not all(value.shape) or not np.isfinite(value).all():
        raise ValueError('expected a nonempty finite matrix')
    return value.copy()


def full_rank(value):
    singular = svd(value, compute_uv=False)
    return np.count_nonzero(singular > RANK_TOL * singular[0]) == value.shape[1]


def inverse_sqrt(value):
    """Principal symmetric inverse square root; never clip deficient eigenvalues."""
    eigenvalues, vectors = eigh(value)
    if eigenvalues[0] <= RANK_TOL * eigenvalues[-1]:
        raise ValueError('selection Gram matrix is singular or ill-conditioned')
    return (vectors / np.sqrt(eigenvalues)) @ vectors.T


def whole_cluster_maps(clusters, members):
    """Enumerate the complete G! group, identity first, destination-to-source."""
    if not isinstance(clusters, int) or clusters < 2 or not isinstance(members, int) or members < 1:
        raise ValueError('need at least two complete clusters and positive size')
    if math.factorial(clusters) > EXACT_LIMIT:
        raise ValueError('exact arrangement limit exceeded')
    return np.array([(np.array(p)[:, None] * members + np.arange(members)).ravel()
                     for p in itertools.permutations(range(clusters))], dtype=int)


def check_maps(rows, clusters, members):
    """Require exhaustive unique whole-cluster bijections, fixed roles and identity."""
    rows = np.asarray(rows)
    n = clusters * members
    if rows.shape != (math.factorial(clusters), n) or rows.dtype.kind not in 'iu':
        raise ValueError('incorrect exact map shape or index type')
    if not np.array_equal(rows[0], np.arange(n)):
        raise ValueError('identity must be first')
    if len(np.unique(rows, axis=0)) != len(rows):
        raise ValueError('duplicate exact arrangements')
    for row in rows:
        if not np.array_equal(np.sort(row), np.arange(n)):
            raise ValueError('map is not a bijection')
        grouped = row.reshape(clusters, members)
        if not np.array_equal(grouped % members, np.tile(np.arange(members), (clusters, 1))):
            raise ValueError('member roles changed')
        if not np.all(grouped // members == grouped[:, :1] // members):
            raise ValueError('a cluster was split')


def theil_clusters(c, members, dropped=None):
    """Return Q=A kron I_m for role-saturated D=C kron I_m, including intercept.

    C has G rows, an initial all-one column and independent cluster covariates.
    Delete r complete clusters with full-rank C rows, selected greedily from
    declared cluster order using design alone. This selects residual coordinates;
    all original observations still contribute to Q'X. No random retry is used.
    """
    c = finite_matrix(c)
    g, r = c.shape
    if not isinstance(members, int) or members < 1 or not np.all(c[:, 0] == 1):
        raise ValueError('need positive cluster size and explicit initial intercept')
    c[:, 1:] -= c[:, 1:].mean(axis=0)
    norms = np.linalg.norm(c[:, 1:], axis=0)
    if np.any(norms == 0):
        raise ValueError('redundant cluster nuisance column')
    c[:, 1:] /= norms
    if not full_rank(c) or g-r < 2:
        raise ValueError('deficient nuisance or fewer than two residual clusters')
    if dropped is None:
        dropped = []
        for i in range(g):
            candidate = c[dropped + [i]]
            if full_rank(candidate.T):
                dropped.append(i)
            if len(dropped) == r:
                break
    dropped = np.asarray(dropped)
    if dropped.dtype.kind not in 'iu' or dropped.shape != (r,) or len(np.unique(dropped)) != r:
        raise ValueError('select exactly r distinct complete clusters')
    if np.any(dropped < 0) or np.any(dropped >= g) or not full_rank(c[dropped]):
        raise ValueError('dropped cluster design is not full rank')
    keep = np.setdiff1d(np.arange(g), dropped)
    rc = np.eye(g) - c @ np.linalg.pinv(c)
    select = np.eye(g)[:, keep]
    a = rc @ select @ inverse_sqrt(select.T @ rc @ select)
    q = np.kron(a, np.eye(members))
    design = np.kron(c, np.eye(members))
    retained_rows = (keep[:, None] * members + np.arange(members)).ravel()
    e = np.eye(g*members)[:, retained_rows]
    # Independent full-design projector and full-size Theil square root.
    u, _, _ = svd(design, full_matrices=False)
    residual = np.eye(g*members) - u @ u.T
    q_full = residual @ e @ inverse_sqrt(e.T @ residual @ e)
    assert_allclose(q, q_full, rtol=RTOL, atol=ATOL)
    assert_allclose(q.T @ q, np.eye(len(retained_rows)), atol=ATOL)
    assert_allclose(q @ q.T, residual, atol=ATOL)
    assert_allclose(q.T @ design, 0, atol=ATOL)
    return dict(Q=q, D=design, retained=retained_rows, dropped=dropped,
                C=c, effective_clusters=g-r, residual=residual)


def check_role_design(z, c, members):
    """Reject nuisance spaces other than the explicitly supported C kron I_m."""
    z, c = finite_matrix(z), finite_matrix(c)
    expected = np.kron(c, np.eye(members))
    if z.shape[0] != expected.shape[0]:
        raise ValueError('nuisance row mismatch')
    p = z @ np.linalg.pinv(z)
    target = expected @ np.linalg.pinv(expected)
    if not np.allclose(p, target, rtol=RTOL, atol=ATOL):
        raise ValueError('nuisance space is not role-saturated cluster design')


def retain_features(raw, residual, cap=0):
    """Freeze residual PCA/rank feature reduction while keeping raw nuisance effects."""
    raw, residual = finite_matrix(raw), finite_matrix(residual)
    centered = raw - raw.mean(axis=0)
    explained = np.linalg.norm(residual, axis=0) <= RANK_TOL*np.linalg.norm(centered, axis=0)
    residual[:, explained] = 0
    _, singular, vt = svd(residual, full_matrices=False)
    if singular[0] == 0:
        raise ValueError('zero residual block')
    rank = int(np.count_nonzero(singular > RANK_TOL * singular[0]))
    retained = min(rank, cap) if cap else rank
    if cap and retained < rank and (singular[retained-1]-singular[retained])/singular[retained-1] <= 1e-6:
        raise ValueError('PCA cap splits tied subspace')
    return raw if retained == raw.shape[1] else raw @ vt[:retained].T


def fixtures():
    """Fixed seed/dimensions; no selection of outcomes based on reference p-values."""
    rng = np.random.default_rng(SEED)
    specs = [
        ('full-equal', 4, 2, 2, 2, 0, 0, 0),
        ('full-x-wide', 4, 2, 3, 2, 0, 0, 0),
        ('full-y-wide', 4, 2, 2, 3, 0, 0, 0),
        ('full-three-roles', 4, 3, 3, 2, 0, 0, 0),
        ('partial-role-intercepts', 5, 2, 2, 2, 1, 0, 0),
        ('partial-x-wide', 6, 2, 3, 2, 2, 0, 0),
        ('partial-y-wide', 6, 2, 2, 3, 2, 0, 0),
        ('partial-three-roles', 5, 3, 3, 2, 1, 0, 0),
        ('partial-pca', 6, 2, 5, 4, 2, 3, 2),
        ('partial-deficient', 6, 2, 3, 2, 2, 0, 0),
        ('partial-alternate-selection', 6, 2, 3, 2, 2, 0, 0),
        ('full-three-modes', 4, 3, 3, 3, 0, 0, 0),
        ('partial-three-modes', 6, 3, 3, 3, 2, 0, 0),
        ('full-independent', 4, 3, 3, 3, 0, 0, 0),
    ]
    result = []
    for name, g, m, p, q, r, px, py in specs:
        if name == 'partial-alternate-selection':
            original = next(f for f in result if f['name'] == 'partial-x-wide')
            result.append(dict(original, name=name, dropped=np.array([1,4])))
            continue
        # Unequal role variances and correlated cluster members make row shuffles
        # and role swaps distinguishable from the allowed whole-cluster group.
        covariance = .35*np.ones((m,m)) + np.diag(np.linspace(.7,1.6,m))
        chol = np.linalg.cholesky(covariance)
        x = np.einsum('ab,gbp->gap', chol, rng.normal(size=(g,m,p))).reshape(g*m,p)
        y = np.einsum('ab,gbp->gap', chol, rng.normal(size=(g,m,q))).reshape(g*m,q)
        if name != 'full-independent':
            y[:,0] += .6*x[:,0]
        c = np.column_stack([np.ones(g)] + ([np.linspace(-1,1,g)] if r == 2 else []))
        dropped = np.array([1,4]) if name == 'partial-alternate-selection' else None
        if r:
            design = np.kron(c, np.eye(m))
            x += design @ rng.normal(size=(r*m,p))*3
            y += design @ rng.normal(size=(r*m,q))*2
        if name == 'partial-deficient':
            role_intercept = np.tile(np.eye(m)[:,0], g)
            x = np.column_stack((x, x[:,0], np.ones(g*m), role_intercept))
            y = np.column_stack((y, y[:,0]))
        # Match the declared AFNI float-input contract before reference arithmetic.
        result.append(dict(name=name, X=x.astype(np.float32).astype(float),
                           Y=y.astype(np.float32).astype(float), C=c, members=m,
                           partial=bool(r), px=px, py=py, dropped=dropped))
    return result


def expected_case(f):
    """Compute every exact tail and export raw/PCA inputs plus actual selection rows."""
    x, y, m = f['X'], f['Y'], f['members']
    g = len(x)//m
    if f['partial']:
        geometry = theil_clusters(f['C'], m, f['dropped'])
        q = geometry['Q']
        x = retain_features(x, geometry['residual'] @ (x-x.mean(0)), f['px'])
        y = retain_features(y, geometry['residual'] @ (y-y.mean(0)), f['py'])
        rows = whole_cluster_maps(geometry['effective_clusters'], m)
        expected = residual_oracle(q.T @ x, q.T @ y, rows)
        # Remove just one role-intercept column; automatic centering supplies
        # the global intercept. This leaves independent centered nuisance columns.
        z = geometry['D'][:,1:]
        selected = geometry['retained']
        eff = geometry['effective_clusters']
        # For any within-cluster covariance, the Kronecker transform must preserve
        # independent residual clusters. Check a non-exchangeable role covariance.
        sigma = .2*np.ones((m,m)) + np.diag(np.arange(1,m+1))
        assert_allclose(q.T @ np.kron(np.eye(g),sigma) @ q,
                        np.kron(np.eye(eff),sigma), atol=ATOL)
    else:
        q = np.eye(len(x)); z = np.empty((len(x),0)); selected = np.arange(len(x)); eff=g
        rows = whole_cluster_maps(g,m)
        expected = ordinary_oracle(x,y,rows)
    check_maps(rows,eff,m)
    # The generic partial oracle shuffles its SECOND argument, as does our
    # ordinary oracle. PermCCA receives (Y,X), so its FIRST argument is moved.
    return dict(name=f['name'], X=x, Y=y, Z=z, Q=q, selected=selected+1,
                members=m, clusters=g, effective_clusters=eff, partial=f['partial'],
                Pset=(rows+1).T, rho=expected['rho'], pfwer=expected['p_fwer'],
                statistics=expected['statistics'], count=expected['count'],
                p=expected['p'], flags=expected['test_flags'])


def rejection_checks():
    """Exercise malformed designs/maps and unchanged degeneracy policy independently."""
    checks = []
    def rejects(name, function):
        try:
            function()
        except ValueError:
            checks.append(name)
        else:
            raise AssertionError('accepted '+name)
    rows = whole_cluster_maps(4,2)
    for name, altered in [('duplicate',np.vstack((rows[:1],rows[:1],rows[2:]))),
                           ('identity-order', rows[::-1]), ('missing', rows[:-1])]:
        rejects(name, lambda altered=altered: check_maps(altered,4,2))
    for name, indices in [('role-swap',[1,0,2,3,4,5,6,7]),
                          ('split-cluster',[0,3,2,1,4,5,6,7]),
                          ('non-bijection',[0,0,2,3,4,5,6,7]),
                          ('out-of-range',[8,1,2,3,4,5,6,7])]:
        altered=rows.copy();altered[1]=indices
        rejects(name,lambda altered=altered:check_maps(altered,4,2))
    rejects('unequal/incomplete clusters',lambda:check_maps(rows[:,:-1],4,2))
    rejects('fractional indices',lambda:check_maps(rows.astype(float),4,2))
    rejects('exact-limit',lambda:whole_cluster_maps(10,2))
    c=np.column_stack((np.ones(6),np.arange(6)))
    rejects('redundant nuisance',lambda:theil_clusters(np.column_stack((c,c[:,1])),2))
    rejects('nonfinite nuisance',lambda:theil_clusters(c*np.nan,2))
    rejects('too few residual clusters',lambda:theil_clusters(c[:3],2))
    rejects('duplicate selection',lambda:theil_clusters(c,2,[0,0]))
    rejects('selection wrong size',lambda:theil_clusters(c,2,[0]))
    rejects('selection out of range',lambda:theil_clusters(c,2,[0,6]))
    c_bad=np.column_stack((np.ones(6),[0,0,1,2,3,4]))
    rejects('singular dropped design',lambda:theil_clusters(c_bad,2,[0,1]))
    rejects('non-product nuisance',lambda:check_role_design(np.ones((12,1)),c,2))
    d=np.kron(c,np.eye(2));check_role_design(d,c,2)
    rejects('nonfinite input',lambda:retain_features(np.full((8,2),np.nan),np.ones((8,2))))
    rejects('zero residual block',lambda:retain_features(np.ones((8,2)),np.zeros((8,2))))
    rejects('tied PCA cut',lambda:retain_features(np.eye(4),np.eye(4),1))
    # Analytic cases stay policy tests, not comparisons with arbitrary upstream
    # directions/roundoff at singular or tied roots.
    from scipy.linalg import hadamard
    h=hadamard(16)[:,1:].astype(float);maps=whole_cluster_maps(4,4)
    zero=ordinary_oracle(h[:,:2],h[:,2:4],maps)
    assert zero['p'][0] == 1 and np.isnan(zero['p_fwer'][1])
    tied=ordinary_oracle(h[:,:3],h[:,:3]*[.6,.6,.2]+h[:,3:6]*np.sqrt(1-np.array([.6,.6,.2])**2),maps)
    assert_array_equal(tied['test_flags'],[0,1,4])
    unit=ordinary_oracle(h[:,:2],h[:,:2],maps)
    assert_array_equal(unit['test_flags'],[2,2]);assert np.isnan(unit['p']).all()
    rng=np.random.default_rng(SEED+1)
    forced=ordinary_oracle(rng.normal(size=(8,6)),rng.normal(size=(8,3)),whole_cluster_maps(4,2))
    assert np.isnan(forced['p']).all()
    # A concrete counterexample: a valid ordinary Theil selector does not make
    # arbitrary row-level nuisance compatible with the old cluster labels.
    generic=np.column_stack((np.ones(12),np.arange(12)**2))
    residual=np.eye(12)-generic@np.linalg.pinv(generic)
    e=np.eye(12)[:,2:]
    q=residual@e@inverse_sqrt(e.T@residual@e)
    sigma=np.array([[1.,.4],[.4,2.]])
    covariance=q.T@np.kron(np.eye(6),sigma)@q
    swap=np.array([2,3,0,1,4,5,6,7,8,9])
    assert np.linalg.norm(covariance[np.ix_(swap,swap)]-covariance)>1e-4
    return checks + ['zero','tied-cut/closure','unit','forced','generic-Theil covariance counterexample']


def audit(out, matlab=None, reference_dir=None):
    """Write exact fixtures and optional genuine MATLAB execution; never infer a pass."""
    out.mkdir(parents=True,exist_ok=False)
    cases=[expected_case(f) for f in fixtures()]
    base=next(f for f in cases if f['name']=='partial-x-wide')
    alternate=next(f for f in cases if f['name']=='partial-alternate-selection')
    assert_allclose(base['rho'],alternate['rho'],rtol=RTOL,atol=ATOL)
    assert not np.allclose(base['Q'],alternate['Q'])
    for f in cases:
        assert np.isfinite(f['statistics']).all(),f['name']
        assert_array_equal(f['flags'],0)
        print('PASS exact oracle/geometry',f['name'],len(f['statistics']),flush=True)
    guards=rejection_checks()
    fixture_file=out/'restricted.mat'
    savemat(fixture_file,{'fixtures':np.array(cases,dtype=object)})
    summary=dict(protocol='m8d_equal_clusters_reference_v1',seed=SEED,
                 production_implementation=False,calibration=False,
                 python=sys.executable,numpy=np.__version__,scipy=scipy.__version__,
                 reference_commit=PIN,reference_sha256=REFERENCE_SHA,
                 guard_checks=guards,fixtures=[dict(name=f['name'],clusters=int(f['clusters']),
                    members=int(f['members']),effective_clusters=int(f['effective_clusters']),
                    arrangements=len(f['statistics']),rho=f['rho'].tolist(),
                    counts=f['count'].tolist(),p=f['p'].tolist(),pfwer=f['pfwer'].tolist()) for f in cases])
    if matlab is not None:
        reference=reference_dir.resolve(strict=True)/'permcca.m'
        if hashlib.sha256(reference.read_bytes()).hexdigest()!=REFERENCE_SHA:
            raise ValueError('PermCCA source does not match frozen SHA-256')
        def quoted(path):
            return "'"+str(path).replace("'","''")+"'"
        command='addpath('+quoted(Path(__file__).resolve().parent)+');cca_restricted_permcca_reference('+','.join(
            quoted(p) for p in (fixture_file.resolve(),(out/'matlab.json').resolve(),reference.parent))+');'
        with (out/'matlab.log').open('w') as log:
            subprocess.run([str(matlab),'-batch',command],stdout=log,stderr=subprocess.STDOUT,check=True)
        summary['matlab']=json.loads((out/'matlab.json').read_text())
    else:
        summary['matlab']='not run'
    summary['source_sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
        (Path(__file__),Path(__file__).with_name('cca_restricted_permcca_reference.m'),
         Path(__file__).with_name('test_cca_inference.py'),Path(__file__).with_name('test_cca_partial.py'))}
    (out/'report.json').write_text(json.dumps(summary,indent=2)+'\n')
    external_status = 'MATLAB passed' if matlab is not None else 'MATLAB not run'
    print('PASS',len(cases),'exact fixtures;',len(guards),'guard/policy checks;',external_status,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True,help='new output directory')
    parser.add_argument('--matlab',type=Path)
    parser.add_argument('--reference-dir',type=Path)
    args=parser.parse_args()
    if bool(args.matlab)!=bool(args.reference_dir):
        parser.error('--matlab and --reference-dir must be provided together')
    audit(args.out,args.matlab,args.reference_dir)
