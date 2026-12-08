#!/usr/bin/env python3
"""C2 contract/leakage audit, before production evaluation or CLI options.

--bin checks existing training fits only. All new-row evaluation here is the
reference implementation, not a claim that 3dCCA implements held-out evaluation.
"""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.linalg import hadamard, lstsq
import cca_heldout_reference as ref
from test_cca import eigen_reference
from test_cli import run, table, write_matrix
from test_cca_partial_cli import inputs

RTOL, ATOL = ref.PROTOCOL['rtol'], ref.PROTOCOL['atol']
CHECKS = []


def checked(name):
    CHECKS.append(name)
    print('PASS', name, flush=True)


def rejects(call, phrase):
    """Require the intended rejection, not an incidental exception."""
    try:
        call()
    except ValueError as error:
        assert phrase in str(error), str(error)
    else:
        raise AssertionError('expected rejection: '+phrase)


def close(a, b):
    assert_allclose(a, b, rtol=RTOL, atol=ATOL)


def fixture():
    rng = np.random.default_rng(ref.PROTOCOL['seed'])
    z = rng.normal(size=(48, 2))
    x = rng.normal(size=(48, 4))*[4, 2, 1, .5]+z@np.array([[2, 1, 0, -2], [0, -1, 3, 1]])+7
    y = x@np.array([[.4, 0, .2], [0, .6, 0], [.3, 0, .1], [0, .3, .8]])
    y += rng.normal(size=(48, 3))+z@np.array([[1, 2, -1], [0, 1, 2]])-4
    x, y, z = (ref.matrix(v) for v in (x, y, z))
    ids = [f'r{i}' for i in range(48)]
    units = [f'u{i//3}' for i in range(48)]
    labels = [f'f{(i//3)%4}' for i in range(48)]
    order = ['f0', 'f1', 'f2', 'f3']
    plans = ref.grouped_splits(ids, units, labels, order, subjects=units, sources=ids)
    return x, y, z, ids, units, labels, order, plans


def numerical_reference(x, y, z, plans):
    """Independent pivoted-QR nuisance solve plus covariance eigen-whitening."""
    cases = []
    for nuisance in (False, True):
        for px, py in ((0, 0), (2, 2)):
            for split in plans:
                train, test = split.train, split.test
                a, b = x[train], y[train]
                model = ref.fit(a, b, z[train] if nuisance else None, px, py)
                if nuisance:
                    design = np.column_stack((np.ones(len(train)), z[train]))
                    new = np.column_stack((np.ones(len(test)), z[test]))
                    bx, _, rank, _ = lstsq(design, a, cond=ref.TOL, lapack_driver='gelsy')
                    by = lstsq(design, b, cond=ref.TOL, lapack_driver='gelsy')[0]
                    ar, br = a-design@bx, b-design@by
                    an, bn = x[test]-new@bx, y[test]-new@by
                else:
                    rank = 1
                    ar, br = a-a.mean(0), b-b.mean(0)
                    an, bn = x[test]-a.mean(0), y[test]-b.mean(0)
                rho, wx, wy, rx, ry = eigen_reference(ar, br, px, py)
                wx *= np.sqrt((len(train)-rank)/(len(train)-1))
                wy *= np.sqrt((len(train)-rank)/(len(train)-1))
                close(model.state['rho'], rho)
                close(model.state['x_weights'], wx); close(model.state['y_weights'], wy)
                assert (model.state['x_rank'], model.state['y_rank']) == (rx, ry)
                for block, value, expected in [('x', x[test], an@wx), ('y', y[test], bn@wy)]:
                    close(ref.project(model, value, block, z[test] if nuisance else None), expected)
                cases.append((nuisance, px, py, split, model))
    checked('16 train/new-row comparisons to QR nuisance and covariance CCA')
    return cases


def leakage(x, y, z, plans):
    """Poison each held-out block separately; inspect the target fold only."""
    rng = np.random.default_rng(ref.PROTOCOL['seed']+1)
    for nuisance in (False, True):
        for px, py in ((0, 0), (2, 2)):
            zz = z if nuisance else None
            baseline, _, _ = ref.evaluate(x, y, zz, plans, px, py, 2)
            for target, split in enumerate(plans):
                original = baseline[target]; model = original['model']
                digest = ref.fingerprint(model)
                for block in ('x', 'y', 'z'):
                    if block == 'z' and not nuisance:
                        continue
                    xx, yy, nz = x.copy(), y.copy(), z.copy()
                    data = {'x': xx, 'y': yy, 'z': nz}[block]
                    data[split.test] += 30*rng.normal(size=data[split.test].shape)+50
                    changed, _, _ = ref.evaluate(xx, yy, nz if nuisance else None, plans, px, py, 2)
                    assert ref.fingerprint(changed[target]['model']) == digest
                    if block == 'x': assert_array_equal(original['ys'], changed[target]['ys'])
                    if block == 'y': assert_array_equal(original['xs'], changed[target]['xs'])
                    assert any(ref.fingerprint(changed[j]['model']) != ref.fingerprint(baseline[j]['model'])
                               for j in range(len(plans)) if j != target)
                for block, values in [('x', x), ('y', y)]:
                    newz = z[split.test] if nuisance else None
                    full = ref.project(model, values[split.test], block, newz)
                    reverse = np.arange(len(full))[::-1]
                    close(ref.project(model, values[split.test][reverse], block,
                                      None if newz is None else newz[reverse]), full[reverse])
                    separate = np.vstack([ref.project(model, values[[i]], block,
                                           z[[i]] if nuisance else None) for i in split.test])
                    close(separate, full)
                    extended = np.r_[split.test, split.train[:3]]
                    close(ref.project(model, values[extended], block, z[extended] if nuisance else None)[:len(full)], full)
                assert ref.fingerprint(model) == digest
                assert all(not v.flags.writeable for v in model.state.values() if isinstance(v, np.ndarray))
    checked('40 held-out X/Y/Z poisons freeze complete target-fold state and opposite scores')
    checked('batch, reorder, subset and extra-row projection invariance; immutable state')
    # Intentionally wrong preprocessing must disagree on this fixture.
    split = plans[0]; train, test = split.train, split.test
    poison = x.copy(); poison[test, 3] += np.linspace(-1000, 1000, len(test))
    good = ref.fit(poison[train], y[train], z[train], 2, 2)
    pooled = ref.fit(poison, y, z, 2, 2)
    assert np.linalg.norm(good.state['x_mean']-pooled.state['x_mean']) > .1
    # Compare slopes in the original Z units; normalized designs have different
    # column scales when n changes, even in the absence of actual leakage.
    good_slopes = good.state['x_beta'][1:]/good.state['zscale'][:, None]
    pooled_slopes = pooled.state['x_beta'][1:]/pooled.state['zscale'][:, None]
    assert np.linalg.norm(good_slopes-pooled_slopes) > 1
    p, q = good.state['x_pca'], pooled.state['x_pca']
    assert np.linalg.norm(p@p.T-q@q.T) > .5
    scores = ref.project(good, poison[test], 'x', z[test])
    assert np.linalg.norm(scores.mean(0)) > .1  # No held-out recentering.
    changed = poison[train].copy(); changed[0] += [30, -9, 4, 20]
    assert ref.fingerprint(ref.fit(changed, y[train], z[train], 2, 2)) != ref.fingerprint(good)
    checked('pooled mean/nuisance/PCA and held-out recentering canaries; training positive control')


def folds_and_boundaries(x, y, z, ids, units, labels, order, plans):
    """Check identity isolation, complementary coverage and future nesting boundary."""
    for s in plans:
        assert not set(s.train) & set(s.test)
        assert_array_equal(np.sort(np.r_[s.train, s.test]), np.arange(len(x)))
    assert_array_equal(np.sort(np.concatenate([s.test for s in plans])), np.arange(len(x)))
    def make(**kw):
        args = dict(row_ids=ids, units=units, assignments=labels, order=order)
        args.update(kw)
        return ref.grouped_splits(**args)
    rejects(lambda: make(row_ids=[ids[1]]+ids[1:]), 'duplicate')
    rejects(lambda: make(row_ids=['']+ids[1:]), 'empty')
    rejects(lambda: make(units=units[:-1]), 'size')
    rejects(lambda: make(assignments=['f1']+labels[1:]), 'unit split')
    rejects(lambda: make(order=order+['empty']), 'unknown or empty')
    rejects(lambda: make(order=order+[order[0]]), 'duplicate')
    rejects(lambda: make(subjects=['same']*48), 'crosses units')
    rejects(lambda: make(sources=['same']*48), 'crosses units')
    rejects(lambda: make(fixed=True), 'train/test')
    few = ['test' if u == 'u0' else 'train' for u in units]
    rejects(lambda: make(assignments=few, order=['train', 'test'], fixed=True), 'two training and test units')
    fixed = make(assignments=['test' if a == 'f0' else 'train' for a in labels], order=['train', 'test'], fixed=True)
    assert len(fixed) == 1
    assert_array_equal(fixed[0].test, plans[0].test)
    # Unequal units are legal for evaluation; no permutation claim is made.
    uneven = ref.grouped_splits([str(i) for i in range(10)], list('abbcccdddd'),
                               ['train']*3+['test']*7, ['train', 'test'], fixed=True)
    assert (len(uneven[0].train), len(uneven[0].test)) == (3, 7)
    outer = plans[0]
    train_ids = [ids[i] for i in outer.train]
    inner = ref.grouped_splits(train_ids, [units[i] for i in outer.train],
                              [labels[i] for i in outer.train], order[1:])
    before = ref.evaluate(x[outer.train], y[outer.train], z[outer.train], inner)[0]
    altered = x.copy(); altered[outer.test] += 1e5
    after = ref.evaluate(altered[outer.train], y[outer.train], z[outer.train], inner)[0]
    for a, b, split in zip(before, after, inner):
        assert not set(outer.train[np.r_[split.train, split.test]]) & set(outer.test)
        assert ref.fingerprint(a['model']) == ref.fingerprint(b['model'])
    checked('10 invalid fold/identity guards; fixed/unequal units; outer-test isolation from inner fits')
    bad = ref.Split('bad', np.r_[plans[0].train, plans[0].test[:1]], plans[0].test, 12, 4)
    rejects(lambda: ref.evaluate(x, y, z, [bad]), 'complementary')
    rejects(lambda: ref.evaluate(x, y[:-1], z, plans), 'row counts')
    rejects(lambda: ref.evaluate(x, y, z, plans, modes=0), 'evaluation request')
    checked('defensive fold-index, row-count and evaluation-request guards')


def degenerate_and_metrics(x, y, z, plans):
    """Exercise estimability, excluded features and explicit undefined outcomes."""
    train, test = plans[0].train, plans[0].test
    zz = np.column_stack((z, z[:, 0], np.ones(len(z))))
    model = ref.fit(x[train], y[train], zz[train])
    close(ref.project(model, x[test], 'x', zz[test]),
          ref.project(ref.fit(x[train], y[train], z[train]), x[test], 'x', z[test]))
    broken = zz[test].copy(); broken[0, -1] += 1
    rejects(lambda: ref.project(model, x[test], 'x', broken), 'estimable')
    broken = zz[test].copy(); broken[0, 2] += 1
    rejects(lambda: ref.project(model, x[test], 'x', broken), 'estimable')
    rejects(lambda: ref.project(model, x[test], 'x'), 'missing')
    rejects(lambda: ref.project(model, x[test, :2], 'x', zz[test]), 'feature dimensions')
    rejects(lambda: ref.fit(x[train]*np.nan, y[train]), 'finite')
    rejects(lambda: ref.fit(x[:2], y[:2]), 'residual dimension')
    rejects(lambda: ref.fit(x, y, px=-1), 'PCA caps')
    # Exact nuisance feature and a constant, then arbitrary held-out changes.
    expanded = np.column_stack((x, z[:, 0], np.ones(len(x))))
    model = ref.fit(expanded[train], y[train], z[train])
    assert_array_equal(model.state['x_excluded'], [False]*4+[True, True])
    altered = expanded[test].copy(); altered[:, -2:] += np.arange(len(test))[:, None]*100
    close(ref.project(model, altered, 'x', z[test]), ref.project(model, expanded[test], 'x', z[test]))
    checked('rank-deficient nuisance estimability, excluded features and invalid numeric inputs')
    h = hadamard(16).astype(float)[:, 1:]
    tied = ref.fit(h[:, :2], h[:, :2])
    rejects(lambda: ref.fit(h[:, :2], h[:, :2], px=1), 'tied PCA')
    zero = ref.fit(h[:, :1], h[:, 1:2])
    unit = ref.fit(h[:, :1], h[:, :1])
    scores = np.arange(6, dtype=float)[:, None]
    for model, xs, ys, k, flag in [
        (tied, np.tile(scores, (1, 2)), np.tile(scores, (1, 2)), 2, ref.TIED),
        (zero, scores, scores, 1, ref.ZERO),
        (unit, scores[:2], scores[:2], 1, ref.TOO_SMALL),
        (unit, np.ones_like(scores), scores, 1, ref.CONSTANT)]:
        values, flags = ref.metric(model, xs, ys, k, 2)
        assert np.isnan(values).all() and (flags & flag).all()
    values, flags = ref.metric(unit, scores, -scores, 2, 2)
    close(values[0], -1)
    assert flags[0] == 0 and np.isnan(values[1]) and flags[1] == ref.MISSING
    assert abs(values[0]) != values[0]  # Deliberately wrong held-out sign selection.
    mean, count = ref.aggregate([[.8, np.nan], [-.4, .6]])
    close(mean[0], .2); assert np.isnan(mean[1]); assert_array_equal(count, [2, 1])
    # Each fold has negative association; arbitrary between-fold offsets reverse pooling.
    a = np.arange(3.); b = -a
    pooled = np.corrcoef(np.r_[a, a+100], np.r_[b, b+100])[0, 1]
    assert pooled > .99 and ref.aggregate([[-1], [-1]])[0][0] == -1
    failed = x.copy(); failed[train] = 0
    records, mean, count = ref.evaluate(failed, y, z, plans)
    assert len(records) == len(plans) and 'zero training feature rank' in records[0]['failure']
    assert np.isnan(mean).all() and count[0] < len(plans)
    # Mode loss in one fold must retain that fold and prevent partial aggregation.
    rankloss = x.copy(); rankloss[train, 1:] = 0
    records, mean, count = ref.evaluate(rankloss, y, None, plans, modes=2)
    assert records[0]['flags'][1] == ref.MISSING and np.isnan(mean[1])
    checked('ties, zero/unit roots, missing modes, small/constant tests, failed-fold coverage')
    checked('held-out sign selection and pooled-score correlation canaries; equal-fold aggregation')


def production_training(binary, root, x, y, z, cases):
    """Compare old production fitting only; new-row API is still reference-only."""
    maximum = 0.
    for serial, (nuisance, px, py, split, model) in enumerate(cases):
        train = split.train; folder = root/str(serial); folder.mkdir()
        if nuisance:
            args = inputs(folder, x[train], y[train], z[train])
        else:
            full = np.zeros((len(train), 24), np.float32); full[:, :x.shape[1]] = x[train]
            write_matrix(folder/'input.nii', full)
            write_matrix(folder/'mask.nii', np.array([[1]*x.shape[1]+[0]*(24-x.shape[1])], np.int16))
            table(folder/'table.txt', folder/'input.nii', y[train])
            args = ['-behav', 'y0,y1,y2', '-mask', folder/'mask.nii', '-dataTableFile', folder/'table.txt']
        args += (['-cca_pca_x', px] if px else [])+(['-cca_pca_y', py] if py else [])
        stem = folder/'fit'
        run(binary, args+['-prefix', str(stem)+'.nii.gz'])
        meta = json.loads(Path(str(stem)+'.cca.json').read_text())
        close(meta['rho'], model.state['rho'])
        assert meta['covariance_denominator'] == model.state['df']
        k = len(meta['rho'])
        for block in ('x', 'y'):
            actual = np.array(meta[block+'_weights']).reshape(-1, k)
            expected = model.state[block+'_weights']
            close(actual, expected)
            maximum = max(maximum, float(np.max(abs(actual-expected))))
        scores = np.loadtxt(str(stem)+'.cca_scores.1D')[:, 1:]
        close(scores[:, :k], ref.project(model, x[train], 'x', z[train] if nuisance else None))
        close(scores[:, k:], ref.project(model, y[train], 'y', z[train] if nuisance else None))
    checked('16 existing production training fits (ordinary/nuisance, full/PCA); no C2 CLI')
    return dict(path=str(binary), sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                cases=len(cases), maximum_absolute_weight_error=maximum)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin', type=Path)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    x, y, z, ids, units, labels, order, plans = fixture()
    cases = numerical_reference(x, y, z, plans)
    leakage(x, y, z, plans)
    folds_and_boundaries(x, y, z, ids, units, labels, order, plans)
    degenerate_and_metrics(x, y, z, plans)
    report = dict(protocol_sha256=ref.PROTOCOL_SHA256, checks=CHECKS,
                  production_heldout_implementation_tested=False)
    if args.bin:
        with tempfile.TemporaryDirectory(prefix='cca-c2-contract-') as folder:
            report['training_binary'] = production_training(args.bin.resolve(strict=True), Path(folder), x, y, z, cases)
    if args.report:
        args.report.write_text(json.dumps(report, indent=2)+'\n')


if __name__ == '__main__':
    main()
