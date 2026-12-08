#!/usr/bin/env python3
"""C1 reference-stage audit; no production separate-nuisance support implied."""
import argparse
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.linalg import hadamard, lstsq, null_space, svd
from scipy.io import savemat

import cca_separate_reference as ref
import cca_heldout_reference as common
from test_cca import eigen_reference


def close(a, b):
    assert_allclose(a, b, rtol=ref.PROTOCOL['rtol'], atol=ref.PROTOCOL['atol'])


def rejects(call, phrase):
    try:
        call()
    except ValueError as error:
        assert phrase in str(error), str(error)
    else:
        raise AssertionError('expected rejection: '+phrase)


def fixtures():
    """Fixed finite fixtures, including both directions of residual inequality."""
    rng = np.random.default_rng(ref.PROTOCOL['seed'])
    result = []
    for name, n, p, q, nx, ny, px, py in (
            ('part-x', 6, 2, 1, 1, 0, 0, 0),
            ('part-y', 6, 1, 2, 0, 1, 0, 0),
            ('unequal-x-smaller', 7, 2, 2, 2, 1, 0, 0),
            ('unequal-y-smaller', 7, 2, 2, 1, 2, 0, 0),
            ('equal-rank-distinct', 7, 2, 2, 2, 2, 0, 0),
            ('ordinary', 24, 4, 2, 0, 0, 0, 0),
            ('bipartial-pca', 32, 7, 5, 2, 3, 3, 2),
            ('common', 24, 4, 3, 2, 2, 0, 0),
            ('nested', 24, 3, 4, 1, 3, 0, 0),
            ('redundant', 24, 4, 3, 2, 3, 0, 0)):
        zx = rng.normal(size=(n, nx)) if nx else None
        zy = rng.normal(size=(n, ny)) if ny else None
        if name == 'common': zy = zx.copy()
        if name == 'nested': zx = zy[:, :1].copy()
        if name == 'redundant':
            zx = np.column_stack((zx, zx[:, 0], np.ones(n)))
            zy = np.column_stack((zy, zy[:, 1], np.ones(n)))
        x = rng.normal(size=(n, p))+3
        y = rng.normal(size=(n, q))+.4*x[:, :1]-2
        if zx is not None: x += zx@rng.normal(size=(zx.shape[1], p))*3
        if zy is not None: y += zy@rng.normal(size=(zy.shape[1], q))*3
        result.append((name, *(ref.matrix(v) if v is not None else None for v in (x, y, zx, zy)), px, py))
    return result


def direct_residual(value, z):
    """Independent pivoted-QR least squares in original observation rows."""
    design = np.ones((len(value), 1)) if z is None else np.column_stack((np.ones(len(value)), z))
    beta, _, rank, _ = lstsq(design, value, cond=ref.TOL, lapack_driver='gelsy')
    return value-design@beta, int(len(value)-rank)


def independent_tails(model, rows):
    """Covariance/eigen fits and coefficient complements independent of QR tails."""
    bx, by = model['x'], model['y']
    x = bx['residual']@bx['v']; y = by['residual']@by['v']
    _, a, b, _, _ = eigen_reference(x, y)
    u = bx['basis'].T@x@np.column_stack((a, null_space(a.T)))
    v = by['basis'].T@y@np.column_stack((b, null_space(b.T)))
    stats = np.empty((len(rows), len(model['rho'])))
    for i, row in enumerate(rows):
        for j in range(len(model['rho'])):
            roots = eigen_reference(bx['basis']@u[row, j:], by['basis']@v[:, j:])[0]
            stats[i, j] = -np.log1p(-roots**2).sum()
    tolerance = 64*np.finfo(float).eps*np.maximum(stats, stats[0])
    counts = np.count_nonzero(stats >= stats[0]-tolerance, axis=0)
    return stats, counts


def audit(export=None):
    records, external = [], []
    rng = np.random.default_rng(ref.PROTOCOL['seed']+1)
    for name, x, y, zx, zy, px, py in fixtures():
        model = ref.fit(x, y, zx, zy, px, py)
        bx, by = model['x'], model['y']
        rx, dx = direct_residual(x, zx); ry, dy = direct_residual(y, zy)
        assert (bx['df'], by['df']) == (dx, dy)
        close(bx['residual'], rx); close(by['residual'], ry)
        roots, a, b, rankx, ranky = eigen_reference(rx, ry, px, py)
        close(roots, model['rho'])
        a *= np.sqrt(dx/(len(x)-1)); b *= np.sqrt(dy/(len(x)-1))
        close(a, bx['weights']); close(b, by['weights'])
        assert (rankx, ranky) == (bx['rank'], by['rank'])
        close(bx['scores'], rx@a); close(by['scores'], ry@b)
        close(bx['scores'].T@bx['scores'], np.eye(len(roots))*dx)
        close(by['scores'].T@by['scores'], np.eye(len(roots))*dy)
        close(bx['scores'].T@by['scores']/np.sqrt(dx*dy), np.diag(roots))
        for item in (bx, by):
            close(item['basis'].T@item['basis'], np.eye(item['df']))
            close(item['basis'].T@item['design'], 0)
            close(item['loadings'], item['residual'].T@item['scores']/(
                np.linalg.norm(item['residual'], axis=0)[:, None]*np.linalg.norm(item['scores'], axis=0)))
        close(ref.fit(y, x, zy, zx, py, px)['rho'], roots)
        order = np.arange(len(x))[::-1]
        reordered = ref.fit(x[order], y[order], None if zx is None else zx[order],
                            None if zy is None else zy[order], px, py)
        close(reordered['rho'], roots)
        close(reordered['x']['scores'], bx['scores'][order])
        close(reordered['y']['scores'], by['scores'][order])
        recoded = ref.fit(x, y, None if zx is None else -2*zx[:, ::-1],
                         None if zy is None else 4*zy[:, ::-1], px, py)
        close(recoded['rho'], roots)
        close(recoded['x']['scores'], bx['scores'])
        close(recoded['y']['scores'], by['scores'])
        if name in ('ordinary', 'common'):
            old = common.fit(x, y, zx, px, py).state
            close(old['rho'], roots); close(old['x_weights'], a); close(old['y_weights'], b)
        if name == 'equal-rank-distinct':
            # Same row count does not make residual coordinates interchangeable.
            wrong = svd(bx['u'].T@by['u'], compute_uv=False)
            assert np.max(abs(wrong-roots)) > 1e-3
        if name == 'nested': assert model['union_dimension'] == dx
        exact = dx <= 5
        rows = ref.exact_maps(dx) if exact else np.array([np.arange(dx)]+[rng.permutation(dx) for _ in range(39)])
        actual = ref.inference(model, rows, exact)
        assert not actual['flags'].any()
        stats, counts = independent_tails(model, rows)
        close(actual['statistics'], stats)
        assert_array_equal(actual['count'], counts)
        assert_array_equal(actual['p'], counts/len(rows))
        assert_array_equal(actual['pfwer'], np.maximum.accumulate(counts/len(rows)))
        u, v = ref.completed_scores(model)
        # Full-rank feature-reduced raw inputs preserve the declared residual PCA.
        external.append(dict(name=name, X=x@bx['v'], Y=y@by['v'],
                             Zx=np.empty((len(x), 0)) if zx is None else zx,
                             Zy=np.empty((len(x), 0)) if zy is None else zy,
                             Qx=bx['basis'], Qy=by['basis'], U=u, V=v,
                             Pset=(rows+1).T, rho=roots, **actual))
        records.append(dict(name=name, dx=dx, dy=dy, exact=exact, arrangements=len(rows),
                            statistics=int(stats.size), max_statistic_error=float(np.max(abs(stats-actual['statistics'])))))
        print('PASS separate nuisance', name, flush=True)
    guards(rng)
    if export:
        savemat(export, {'fixtures': np.array(external, dtype=object)})
    return dict(protocol=ref.PROTOCOL['protocol'], protocol_sha256=ref.PROTOCOL_SHA256,
                production_enabled=False, calibration_run=False, fixtures=records,
                guards='passed')


def guards(rng):
    """Degenerate spaces, redundant features, invalid designs/maps and tied cuts."""
    x = rng.normal(size=(16, 3)); y = rng.normal(size=(16, 2))
    z = np.arange(16, dtype=float)[:, None]
    ordinary = ref.fit(x, y)
    redundant = ref.fit(np.column_stack((x, x[:, 0], np.ones(16), z)), y, z)
    assert redundant['x']['excluded'][-2:].all()
    assert np.isnan(redundant['x']['loadings'][-2:]).all()
    close(redundant['rho'], ref.fit(x, y, z)['rho'])
    for call, phrase in (
            (lambda: ref.fit(x, y[:-1]), 'rows'),
            (lambda: ref.fit(x, y, z[:-1]), 'nuisance rows'),
            (lambda: ref.fit(x, y, z*np.nan), 'finite'),
            (lambda: ref.fit(x*np.inf, y), 'finite'),
            (lambda: ref.fit(x[:, :0], y), 'nonempty'),
            (lambda: ref.fit(x, y, px=-1), 'caps'),
            (lambda: ref.fit(x, y, px=1.5), 'caps'),
            (lambda: ref.fit(x, y, np.eye(16)), 'residual dimension'),
            (lambda: ref.fit(np.ones((16, 2)), y), 'zero residual'),
            (lambda: ref.fit(z, y, z), 'zero residual'),
            (lambda: ref.exact_maps(9), 'oversized')):
        rejects(call, phrase)
    h = hadamard(16)[:, 1:].astype(float)
    rejects(lambda: ref.fit(h[:, :3], y, px=2), 'tied PCA')
    unit = ref.fit(h[:, :2], h[:, :2], h[:, 5:6], h[:, 6:8])
    assert_array_equal(ref.inference(unit, [np.arange(unit['x']['df'])])['flags'], [2, 2])
    zero = ref.fit(h[:, :2], h[:, 2:4], h[:, 5:6], h[:, 6:8])
    zi = ref.inference(zero, [np.arange(zero['x']['df'])])
    assert zi['p'][0] == 1 and zi['flags'][1] == 1
    correlations = np.array([.8, .8, .2])
    tied = ref.fit(h[:, :3], h[:, :3]*correlations+h[:, 3:6]*np.sqrt(1-correlations**2),
                   h[:, 8:9], h[:, 9:11])
    assert_array_equal(ref.inference(tied, [np.arange(tied['x']['df'])])['flags'], [0, 1, 4])
    small = hadamard(8)[:, 1:].astype(float)
    capacity = ref.fit(small[:, [0, 3, 4, 5]], small[:, [0, 1, 2, 6]], small[:, 1:3], small[:, 3:5])
    assert capacity['x']['df'] == capacity['y']['df'] == 5
    assert capacity['union_dimension'] == 7 and capacity['forced'] == 1
    assert np.count_nonzero(capacity['rho'] >= 1-ref.GAP) == 1
    rows = np.tile(np.arange(ordinary['x']['df']), (2, 1))
    assert_array_equal(ref.inference(ordinary, rows)['p'], 1)
    bad = rows.copy(); bad[1, 0] = bad[1, 1]
    rejects(lambda: ref.inference(ordinary, bad), 'bijection')
    rejects(lambda: ref.inference(ordinary, rows.astype(float)), 'integer')
    rejects(lambda: ref.inference(ordinary, rows[:, :-1]), 'shape')
    rejects(lambda: ref.inference(ordinary, rows[:, ::-1]), 'identity')
    rejects(lambda: ref.maps([[0, 1], [0, 1]], 2, True), 'exact')
    print('PASS rank, normalization, common-fit compatibility and negative guards', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export-matlab', type=Path)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    report = audit(args.export_matlab)
    if args.report:
        args.report.write_text(json.dumps(report, indent=2)+'\n')
