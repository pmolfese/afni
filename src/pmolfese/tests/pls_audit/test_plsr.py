#!/usr/bin/env python3
"""M7: independent SVD-deflation/sklearn, MVPA parity, nested CV and SE replay.

The sklearn comparison explicitly disables scaling and uses a squared-change
tolerance matching AFNI's weight-change tolerance. It is optional for routine
CTest; --external makes that dependency/check mandatory for release validation.
"""
import argparse
import csv
import json
from pathlib import Path
import struct
import tempfile

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from test_cli import write_matrix, read_map, run


def oracle(x, y, count):
    """Independent PLS regression via an SVD at each regression deflation."""
    xm, ym = x.mean(0), y.mean(0)
    xx, yy = x-xm, y-ym
    weights, loads, rotations, scores, responses = [], [], [], [], []
    for _ in range(min(count, len(x)-1, x.shape[1])):
        u, singular, _ = np.linalg.svd(xx.T @ yy, full_matrices=False)
        if singular[0] < 1e-12:
            break
        w = u[:, 0]; w *= 1 if w[np.argmax(abs(w))] >= 0 else -1
        t = xx @ w; tt = t @ t
        if tt < 1e-12:
            break
        p, q = xx.T @ t/tt, yy.T @ t/tt
        r = w.copy()
        for old_r, old_p in zip(rotations, loads):
            r -= old_r*(old_p @ w)
        weights.append(w); loads.append(p); rotations.append(r); scores.append(t); responses.append(q)
        xx = xx-np.outer(t, p); yy = yy-np.outer(t, q)
    w, p, r, t, q = map(np.array, (weights, loads, rotations, scores, responses))
    coef = r.T @ q if len(r) else np.zeros((x.shape[1], y.shape[1]))
    return dict(w=w, p=p, r=r, t=t, q=q, coef=coef, intercept=ym-xm@coef)


def audit(binary, mvpa, root, external):
    rng = np.random.default_rng(2026120107)
    n, p = 24, 4
    x = rng.normal(size=(n, p)).astype(np.float32)
    y = (x @ rng.normal(size=(p, 2))+rng.normal(size=(n, 2))*.15).astype(np.float32)
    fold, inner = np.arange(n)//6, np.arange(n)%3
    mask = root/'mask.nii'
    write_matrix(mask, np.array([[1]*p+[0]*(24-p)], np.int16))
    serial = 0

    def inputs(xx=x, yy=y, folds=fold, subjects=None):
        xf, tf = root/'input.nii', root/'table.txt'
        full = np.zeros((len(xx), 24), np.float32); full[:, :p] = xx
        write_matrix(xf, full)
        with tf.open('w') as stream:
            w = csv.writer(stream, delimiter=' ', lineterminator='\n')
            w.writerow(['Subj', 'Fold', 'Inner', 'Sample']+[f'y{j}' for j in range(yy.shape[1])]+['InputFile'])
            for i in range(len(xx)):
                w.writerow([subjects[i] if subjects else f's{i}', f'f{folds[i]}', f'i{inner[i]}', f'row{i}', *yy[i], f'{xf}[{i}]'])
        return tf

    def invoke(opts=(), xx=x, yy=y, good=True, subjects=None):
        nonlocal serial
        serial += 1; stem = root/f'fit{serial}'
        tf = inputs(xx, yy, subjects=subjects)
        args = ['-method', 'plsr', '-mode', 'behavior', '-behav', ','.join(f'y{j}' for j in range(yy.shape[1])),
                '-mask', mask, '-dataTableFile', tf, '-prefix', str(stem)+'.nii.gz', '-reg_tol', '1e-12']+list(opts)
        run(binary, args, good=good)
        if not good:
            assert not list(root.glob(stem.name+'.*'))
            return stem, None
        return stem, json.loads(Path(str(stem)+'.plsr.json').read_text())

    for qq in (1, 2):
        for count in (1, 2, 3):
            yy = y[:, :qq]
            stem, meta = invoke(['-pls_components', str(count)], yy=yy)
            fit = oracle(x.astype(float), yy.astype(float), count)
            assert meta['components'] == count
            assert_allclose(np.array(meta['coef']).reshape(p, qq), fit['coef'], rtol=1e-9, atol=1e-10)
            assert_allclose(meta['intercept'], fit['intercept'], rtol=1e-9, atol=1e-10)
            data, header = read_map(str(stem)+'.plsr_coef.nii.gz')
            _, original = read_map(root/'input.nii')
            assert struct.unpack_from('<h', header, 68)[0] == 0  # no statistical intent
            # AFNI may serialize zero with a different sign bit; compare the
            # affine values exactly, rather than requiring identical bytes.
            assert_array_equal(struct.unpack_from('<12f', header, 280),
                               struct.unpack_from('<12f', original, 280))
            assert_array_equal(struct.unpack_from('<3h', header, 42),
                               struct.unpack_from('<3h', original, 42))
            assert_allclose(data[:p], fit['coef'], rtol=2e-7, atol=2e-7)
            assert not data[p:].any()
            for suffix, expected in (('weight', fit['w']), ('loading', fit['p']), ('rotation', fit['r'])):
                assert_allclose(read_map(str(stem)+'.plsr_'+suffix+'.nii.gz')[0][:p].T, expected, rtol=2e-7, atol=2e-7)
            ss = (fit['t']**2).sum(1)[:, None]*fit['q']**2
            vip = np.sqrt(p*((ss.sum(1)[:, None]*fit['w']**2).sum(0))/ss.sum())
            assert_allclose(meta['vip'], vip, rtol=1e-9, atol=1e-10)
            assert_allclose(np.loadtxt(str(stem)+'.plsr_components.1D', ndmin=2)[:, 3], ss.ravel(), rtol=1e-9, atol=1e-10)
            assert_allclose(np.loadtxt(str(stem)+'.plsr_scores.1D', ndmin=2)[:, 2], fit['t'].T.ravel(), rtol=1e-9, atol=1e-10)
            if external:
                from sklearn.cross_decomposition import PLSRegression
                ref = PLSRegression(n_components=count, scale=False, max_iter=50000, tol=1e-24).fit(x.astype(float), yy.astype(float))
                assert_allclose(np.array(meta['coef']).reshape(p, qq), ref.coef_.T, rtol=1e-9, atol=1e-10)
                assert_allclose(meta['intercept'], yy.mean(0, dtype=float)-x.mean(0, dtype=float)@ref.coef_.T, rtol=1e-9, atol=1e-10)
    print('PASS PLS1/PLS2 coefficients, components, SS and VIP; external=', external)

    # Direct frontend prediction and nested-selection equivalence, same raw X/Y.
    opts = ['-cv_fold', 'Fold', '-pls_components_grid', '1,2,3', '-inner_cv_fold', 'Inner']
    stem, meta = invoke(opts)
    mvstem = root/'mvpa'
    run(mvpa, ['-mode', 'decode', '-method', 'pls', '-target_columns', 'y0,y1', '-scale', 'none',
               '-dataTable', '@'+str(root/'table.txt'), '-mask', mask, '-cv_column', 'Fold', '-inner_cv_column', 'Inner',
               '-pls_components_grid', '1,2,3', '-reg_tol', '1e-12', '-reg_max_iter', '50000',
               '-save_predictions', str(mvstem)+'.pred', '-prefix', mvstem])
    with open(str(mvstem)+'.pred') as stream:
        lines = [s[11:] if s.startswith('# Columns: ') else s for s in stream
                 if not s.startswith('#') or s.startswith('# Columns: ')]
    records = list(csv.DictReader(lines, delimiter='\t'))
    actual = np.loadtxt(str(stem)+'.plsr_predictions.1D')[:, 4].reshape(n, 2)
    # MVPA response names and row labels preserve original sample identities.
    for record in records:
        i = int(record['Sample'][3:]); j = int(record['Response'][1:])
        assert_allclose(actual[i, j], float(record['Predicted']), rtol=2e-6, atol=2e-6)
    tuning = np.loadtxt(str(stem)+'.plsr_tuning.1D')
    expected_predictions = np.zeros_like(y)
    for f in range(4):
        losses = []
        for count in (1, 2, 3):
            sums, bases = np.zeros(2), np.zeros(2)
            for h in range(3):
                tr = (fold != f) & (inner != h); te = (fold != f) & (inner == h)
                fit = oracle(x[tr].astype(float), y[tr].astype(float), count)
                pred = (x[te]@fit['coef']+fit['intercept']).astype(np.float32)
                baseline = y[tr].mean(0, dtype=float).astype(np.float32)
                sums += ((y[te].astype(float)-pred)**2).sum(0)
                bases += ((y[te].astype(float)-baseline)**2).sum(0)
            losses.append(np.mean(sums/bases))
        rows = tuning[tuning[:, 0] == f+1]
        assert_allclose(rows[:, 3], losses, rtol=2e-6, atol=2e-7)
        chosen = int(np.argmin(losses)); assert rows[chosen, 4] == 1
        fit = oracle(x[fold != f].astype(float), y[fold != f].astype(float), chosen+1)
        expected_predictions[fold == f] = x[fold == f]@fit['coef']+fit['intercept']
    assert_allclose(actual, expected_predictions, rtol=2e-6, atol=2e-6)
    changed = y.copy(); changed[fold == 0] += 100
    other, _ = invoke(opts, yy=changed)
    altered = np.loadtxt(str(other)+'.plsr_predictions.1D')[:, 4].reshape(n, 2)
    assert_array_equal(actual[fold == 0], altered[fold == 0])
    assert_array_equal(tuning[tuning[:, 0] == 1], np.loadtxt(str(other)+'.plsr_tuning.1D')[:3])
    print('PASS MVPA and independent nested predictions/selection; held-out Y cannot affect its fit')

    # MVPA's PLS CLI has no coefficient export. Predict an intercept/basis probe
    # in a fixed held-out partition to independently expose its fitted affine
    # map. Float predictions set the serialization tolerance for this comparison.
    probe = np.vstack([np.zeros(p), np.eye(p)]).astype(np.float32)
    full = np.zeros((n+p+1, 24), np.float32); full[:, :p] = np.vstack([x, probe])
    probe_x, probe_table = root/'probe.nii', root/'probe.txt'
    write_matrix(probe_x, full)
    with probe_table.open('w') as stream:
        w = csv.writer(stream, delimiter=' ', lineterminator='\n')
        w.writerow(['Subj', 'Sample', 'Split', 'y0', 'y1', 'InputFile'])
        for i in range(n+p+1):
            w.writerow([f's{i}', f'row{i}', 'train' if i < n else 'test',
                        *(y[i] if i < n else [0, 0]), f'{probe_x}[{i}]'])
    run(mvpa, ['-mode', 'decode', '-method', 'pls', '-target_columns', 'y0,y1', '-scale', 'none',
               '-dataTable', '@'+str(probe_table), '-mask', mask, '-partition_column', 'Split',
               '-pls_components', '2', '-reg_tol', '1e-12', '-reg_max_iter', '50000',
               '-save_predictions', root/'probe.pred', '-prefix', root/'probe_fit'])
    with (root/'probe.pred').open() as stream:
        records = list(csv.DictReader((s[11:] if s.startswith('# Columns: ') else s for s in stream
                                       if not s.startswith('#') or s.startswith('# Columns: ')), delimiter='\t'))
    prediction = np.zeros((p+1, 2))
    for record in records:
        i = int(record['Sample'][3:])-n
        if i >= 0:
            prediction[i, int(record['Response'][1:])] = float(record['Predicted'])
    assert_allclose(prediction[0], meta['intercept'], rtol=2e-6, atol=2e-6)
    assert_allclose(prediction[1:]-prediction[0], np.array(meta['coef']).reshape(p, 2), rtol=2e-6, atol=2e-6)
    print('PASS direct MVPA fitted intercept and coefficient equivalence via held-out basis probes')

    # Replay the exact subject indices in the independent coefficient oracle.
    plan = root/'boot.txt'
    stem, meta = invoke(['-bootstrap', '29', '-bootstrap_seed', '42', '-bootstrap_save', str(plan)])
    draws = np.array([[int(v)-1 for v in line.split()[2:]] for line in plan.read_text().splitlines() if line.startswith('draw ')])
    values = []
    for draw in draws:
        fit = oracle(x[draw].astype(float), y[draw].astype(float), 2)
        values.append(np.r_[fit['coef'].ravel(), fit['intercept']])
    bs = np.loadtxt(str(stem)+'.plsr_bootstrap.1D')
    assert meta['bootstrap_component_changes'] == 0
    assert_allclose(bs[:, 2], np.mean(values, axis=0), rtol=1e-9, atol=1e-10)
    assert_allclose(bs[:, 3], np.std(values, axis=0, ddof=1), rtol=1e-9, atol=1e-10)
    replay, _ = invoke(['-bootstrap_load', str(plan)])
    assert Path(str(stem)+'.plsr_bootstrap.1D').read_bytes() == Path(str(replay)+'.plsr_bootstrap.1D').read_bytes()
    zero, meta = invoke(xx=np.zeros_like(x))
    assert meta['components'] == 0 and meta['vip'] == [None]*p
    assert not Path(str(zero)+'.plsr_weight.nii.gz').exists()
    assert not read_map(str(zero)+'.plsr_vip_valid.nii.gz')[0].any()
    _, constant = invoke(yy=np.ones_like(y))
    assert constant['components'] == 0 and constant['vip'] == [None]*p
    assert_array_equal(constant['intercept'], [1, 1])
    # A wide fit must cap storage/count at n-1; exact collinearity must exhaust
    # covariance without manufacturing additional components.
    _, wide = invoke(['-pls_components', '20'], xx=x[:3], yy=y[:3])
    reference = oracle(x[:3].astype(float), y[:3].astype(float), 20)
    assert wide['components'] == 2
    assert_allclose(np.array(wide['coef']).reshape(p, 2), reference['coef'], rtol=1e-9, atol=1e-10)
    collinear = np.zeros_like(x); collinear[:, 0] = x[:, 0]; collinear[:, 1] = 2*x[:, 0]
    _, deficient = invoke(['-pls_components', '20'], xx=collinear)
    reference = oracle(collinear.astype(float), y.astype(float), 20)
    assert deficient['components'] == 1
    assert_allclose(np.array(deficient['coef']).reshape(p, 2), reference['coef'], rtol=1e-9, atol=1e-10)
    # Discrete rank loss in at least one resample invalidates ALL SEs.
    discrete = np.zeros_like(x); discrete[0, 0] = 1
    failed, meta = invoke(['-bootstrap', '29', '-bootstrap_seed', '42'], xx=discrete)
    assert meta['bootstrap_component_changes'] > 0
    bs = np.loadtxt(str(failed)+'.plsr_bootstrap.1D')
    assert np.isnan(bs[:, 3]).all() and not bs[:, 4].any()
    diagnostics = np.loadtxt(str(failed)+'.plsr_bootstrap_draws.1D')
    assert_array_equal(diagnostics[:, 2], diagnostics[:, 1] == meta['components'])
    assert np.count_nonzero(diagnostics[:, 2] == 0) == meta['bootstrap_component_changes']
    assert not read_map(str(failed)+'.plsr_coef_se_valid.nii.gz')[0].any()
    assert not read_map(str(failed)+'.plsr_coef_se.nii.gz')[0].any()
    for bad in (['-normalization', 'correlation'], ['-permute_test'], ['-bootstrap_interval', 'nested'],
                ['-pls_components_grid', '1,2'], ['-inner_cv_fold', 'Inner'], ['-pls_components', '0'],
                ['-reg_max_iter', '1']):
        invoke(bad, good=False)
    # Paired conditions: both outer and inner splits must keep subjects intact.
    tf = inputs()
    rows = list(csv.reader(tf.open(), delimiter=' '))
    rows[0].insert(-1, 'Condition')
    for i, row in enumerate(rows[1:]):
        row[0] = f's{i//2}'; row[2] = f'i{(i//2)%3}'; row.insert(-1, f'c{i%2}')
    with tf.open('w') as stream:
        csv.writer(stream, delimiter=' ', lineterminator='\n').writerows(rows)
    common = ['-method', 'plsr', '-mode', 'behavior', '-behav', 'y0,y1', '-mask', mask,
              '-dataTableFile', tf, '-cv_fold', 'Fold', '-pls_components_grid', '1,2', '-inner_cv_fold', 'Inner']
    run(binary, common+['-prefix', root/'paired'])
    rows[2][1] = 'f1'
    with tf.open('w') as stream:
        csv.writer(stream, delimiter=' ', lineterminator='\n').writerows(rows)
    run(binary, common+['-prefix', root/'crossed'], good=False, contains='subject crosses')
    assert not list(root.glob('crossed.*'))
    # Output reservation must reject overwrites/collisions before text creation.
    inputs()
    existing = root/'reserved.plsr_coef.nii.gz'; existing.write_text('keep')
    run(binary, ['-method', 'plsr', '-mode', 'behavior', '-behav', 'y0,y1', '-mask', mask,
                 '-dataTableFile', tf, '-prefix', root/'reserved.nii.gz'], good=False)
    assert existing.read_text() == 'keep' and not (root/'reserved.plsr.json').exists()
    print('PASS bootstrap SE oracle/replay, intercept-only/VIP validity, rank-loss policy and invalid options')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin', type=Path, required=True)
    parser.add_argument('--mvpa', type=Path, required=True)
    parser.add_argument('--external', action='store_true')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='pls-m7-') as tmp:
        audit(args.bin.resolve(strict=True), args.mvpa.resolve(strict=True), Path(tmp), args.external)
        # Keep short-write detection in the registered PLSR/main-suite checks.
        from test_frontend_refactor import write_failure
        write_failure(args.bin.resolve(strict=True), Path(tmp))


if __name__ == '__main__':
    main()
