#!/usr/bin/env python3
"""M9a contract tests: independent primal/dual/eigen checks and nested leakage.

Optional --bin checks existing zero-ridge CCA compatibility and rejects proposed
ridge/tuning options. It never claims that production ridge fitting was tested.
"""
import argparse
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.linalg import block_diag, eigh, hadamard, svd
import cca_heldout_reference as c2
import cca_ridge_reference as ref
from test_cca_heldout import fixture
from test_cli import run
from test_cca_partial_cli import inputs

RTOL, ATOL = ref.PROTOCOL['comparison_rtol'], ref.PROTOCOL['comparison_atol']
CHECKS = []
REFERENCE_CASES = []
MAXIMUM = 0.
NEGATIVE_CASES = 0.


def close(a, b):
    global MAXIMUM
    assert_allclose(a, b, rtol=RTOL, atol=ATOL)
    a, b = np.asarray(a), np.asarray(b)
    if a.size and np.isfinite(a-b).any(): MAXIMUM = max(MAXIMUM, float(np.nanmax(abs(a-b))))


def checked(text):
    CHECKS.append(text); print('PASS', text, flush=True)


def reject(call):
    global NEGATIVE_CASES
    try: call()
    except (ValueError, TypeError):
        NEGATIVE_CASES += 1
        return
    raise AssertionError('invalid request accepted')


def check_model(x, y, z, px, py, pair):
    """Compare two solves and a symmetric generalized eigenproblem, plus KKT equations."""
    models = [ref.fit(x, y, z, *pair, px, py, solver) for solver in ('primal', 'dual')]
    s = models[0].state; k = len(s['rho']); df = s['df']
    close(s['objective_roots'], models[1].state['objective_roots'])
    rx, ry = ref.residual(models[0], x, 'x', z), ref.residual(models[0], y, 'y', z)
    vx, vy = s['x_pca'], s['y_pca']; a, b = s['x_weights'], s['y_weights']
    sx, sy, cross = rx.T@rx/df, ry.T@ry/df, rx.T@ry/df
    mx, my = sx+s['lambda_x']*np.eye(s['p']), sy+s['lambda_y']*np.eye(s['q'])
    close(a.T@mx@a, np.eye(k)); close(b.T@my@b, np.eye(k))
    close(a.T@cross@b, np.diag(s['objective_roots']))
    # KKT equations on the declared supports (PCA is a restriction, not ridge).
    close(vx.T@(cross@b-mx@a*s['rho']), np.zeros((vx.shape[1], k)))
    close(vy.T@(cross.T@a-my@b*s['rho']), np.zeros((vy.shape[1], k)))
    reduced = vx.T@cross@vy; nr, nc = reduced.shape
    h = np.block([[np.zeros((nr, nr)), reduced], [reduced.T, np.zeros((nc, nc))]])
    metric = block_diag(vx.T@mx@vx, vy.T@my@vy)
    eigenvalues = eigh(h, metric, eigvals_only=True)
    close(s['rho'], eigenvalues[-k:][::-1])
    assert np.all(s['rho'] >= -ATOL) and np.all(s['rho'] <= s['identifiability_scale']*(1+RTOL))
    if not np.any(s['flags']):
        for block in ('x', 'y'):
            close(s[block+'_weights'], models[1].state[block+'_weights'])
            close(c2.project(models[0], x if block == 'x' else y, block, z),
                  c2.project(models[1], x if block == 'x' else y, block, z))
    else:
        # Nonidentified individual vectors are not a parity target.
        for block in ('x', 'y'):
            w = s[block+'_weights']; other = models[1].state[block+'_weights']
            close(w@np.linalg.pinv(w), other@np.linalg.pinv(other))
    return models[0]


def algebra():
    rng = np.random.default_rng(ref.PROTOCOL['seed'])
    x, y, z, *_ = fixture()
    cases = [('ordinary', x, y, None, 0, 0), ('nuisance', x, y, z, 0, 0),
             ('pca', x, y, z, 2, 2)]
    wide = rng.normal(size=(18, 31)); wy = rng.normal(size=(18, 24))
    cases += [('wide', wide, wy, None, 0, 0), ('wide-pca', wide, wy, None, 5, 4),
              ('deficient', np.c_[x, x[:, 0], np.ones(len(x))], y, None, 0, 0),
              ('duplicate-z', x, y, np.c_[z, z[:, 0], np.ones(len(z))], 0, 0)]
    h = hadamard(16).astype(float)[:, 1:]
    cases += [('tied', h[:, :2], h[:, :2], None, 0, 0),
              ('zero', h[:, :2], h[:, 2:4], None, 0, 0),
              ('one-feature', x[:, :1], y[:, :1], z, 0, 0)]
    pairs = [(0., 0.), (0., .4), (.3, 0.), (.03, 2.), (1., 1.), (100., 30.)]
    for name, xx, yy, zz, px, py in cases:
        xx, yy = c2.matrix(xx), c2.matrix(yy)
        zz = None if zz is None else c2.matrix(zz)
        for pair in pairs:
            model = check_model(xx, yy, zz, px, py, pair)
            state = model.state
            REFERENCE_CASES.append(dict(name=name, shape_x=list(xx.shape), shape_y=list(yy.shape),
                px=px, py=py, alpha=list(pair), df=state['df'],
                tau=[state['tau_x'], state['tau_y']], physical_lambda=[state['lambda_x'], state['lambda_y']],
                objective_roots=state['objective_roots'].tolist(),
                training_score_correlations=state['training_score_correlations'].tolist(),
                flags=state['flags'].tolist(), identifiability_scale=state['identifiability_scale']))
            if pair == (0., 0.):
                old = c2.fit(xx, yy, zz, px, py)
                close(model.state['rho'], old.state['rho'])
                if not np.any(old.state['flags']):
                    close(model.state['x_weights'], old.state['x_weights'])
                    close(model.state['y_weights'], old.state['y_weights'])
    checked('60 ordinary/nuisance/PCA/wide/deficient/tied/zero/scalar primal-dual-generalized-eigen cases and KKT constraints')
    # Scalar identity: root is |r|/sqrt((1+alpha_x)(1+alpha_y)), scores keep raw r.
    m = ref.fit(x[:, :1], y[:, :1], None, 3, 8)
    r = abs(np.corrcoef(x[:, 0], y[:, 0])[0, 1])
    close(m.state['rho'], [r/6]); close(m.state['training_score_correlations'], [r])
    close(np.var(c2.project(m, x[:, :1], 'x'), ddof=1), .25)
    # Block-wide powers of two preserve input precision exactly; lambda scales quadratically.
    a = ref.fit(x, y, z, .3, 2); b = ref.fit(x*8, y/4, z, .3, 2)
    close(a.state['rho'], b.state['rho'])
    close(b.state['lambda_x'], 64*a.state['lambda_x']); close(b.state['lambda_y'], a.state['lambda_y']/16)
    close(c2.project(a, x, 'x', z), c2.project(b, x*8, 'x', z))
    close(c2.project(a, y, 'y', z), c2.project(b, y/4, 'y', z))
    # Appending zero columns leaves retained support/penalty scale unchanged.
    padded = ref.fit(np.c_[x, np.zeros(len(x))], y, z, .3, 2)
    close(a.state['tau_x'], padded.state['tau_x']); close(a.state['rho'], padded.state['rho'])
    # Anisotropic feature scaling is intentionally NOT invariant under isotropic ridge.
    scaled = x.copy(); scaled[:, 0] *= 8
    assert np.max(abs(a.state['rho']-ref.fit(scaled, y, z, .3, 2).state['rho'])) > 1e-3
    # Crossproduct versus covariance penalty conversion, including nuisance df.
    rx, ry = ref.residual(a, x, 'x', z), ref.residual(a, y, 'y', z)
    vx, vy = a.state['x_pca'], a.state['y_pca']; df = a.state['df']
    roots, _, _ = ref._primal(rx@vx, ry@vy, 1, df*a.state['lambda_x'], df*a.state['lambda_y'])
    close(roots, a.state['rho'])
    wrong, _, _ = ref._primal(rx@vx, ry@vy, 1, a.state['lambda_x'], a.state['lambda_y'])
    assert np.max(abs(wrong-a.state['rho'])) > .1
    # Large-ridge LIMIT: directions approach covariance SVD; roots shrink, scores are not PLS scores.
    large = ref.fit(x, y, None, 1e8, 1e8); s = large.state
    assert not np.any(s['flags']), 'large penalty shrinkage alone must not flag zero/tied roots'
    cross = (x-x.mean(0)).T@(y-y.mean(0))/(len(x)-1)
    u, sigma, vt = svd(cross, full_matrices=False)
    for actual, expected in ((s['x_weights'], u), (s['y_weights'], vt.T)):
        cosine = abs(np.sum(actual/np.linalg.norm(actual, axis=0)*expected, axis=0))
        assert np.min(cosine) > 1-1e-10
    assert_allclose(s['rho']*np.sqrt(s['lambda_x']*s['lambda_y']), sigma, rtol=1e-7, atol=1e-10)
    fingerprint = c2.fingerprint(a)
    for block, value in (('x', x), ('y', y)):
        score = c2.project(a, value, block, z)
        close(np.vstack([c2.project(a, value[:7], block, z[:7]), c2.project(a, value[7:], block, z[7:])]), score)
        close(c2.project(a, value[::-1], block, z[::-1]), score[::-1])
    assert c2.fingerprint(a) == fingerprint
    checked('immutable frozen ridge projection is batch/reorder invariant')
    checked('analytic scalar roots versus Pearson, penalized score units, block scaling, zero padding, df conversion and large-ridge directional limit')


def plans_for(ids, units, labels, order, fixed=False):
    outer = c2.grouped_splits(ids, units, labels, order, subjects=units, fixed=fixed)
    inner = {}
    for split in outer:
        parents = list(dict.fromkeys(units[i] for i in split.train))
        assigned = {unit: f'i{j%3}' for j, unit in enumerate(parents)}
        inner[split.name] = ([assigned[units[i]] for i in split.train], ['i0', 'i1', 'i2'])
    return ref.nested_plan(ids, units, labels, order, inner, subjects=units, fixed=fixed)


def signature(record):
    """All selection evidence plus the outer fit; exclude outer evaluation outcomes."""
    trials = [[dict(model=c2.fingerprint(v['model']) if 'model' in v else None,
                    score=v['values'].tolist(), flags=v['flags'].tolist(),
                    failure=v.get('failure'), train=v['train'].tolist(), test=v['test'].tolist())
               for v in candidate] for candidate in record['inner']]
    return json.dumps(dict(inner=trials, means=record['selection_means'].tolist(), coverage=record['selection_count'].tolist(), selected=record['selected'],
                           outer=c2.fingerprint(record['outer']['model']) if 'model' in record['outer'] else None),
                      sort_keys=True)


def leakage():
    x, y, z, ids, units, labels, order, _ = fixture()
    plan = plans_for(ids, units, labels, order)
    grid = [(0., 0.), (.01, .1), (.1, .01), (1., 1.), (10., .1)]
    outer_poison = inner_poison = 0
    for nuisance in (None, z):
        for px, py in ((0, 0), (2, 2)):
            baseline, mean, count = ref.nested(x, y, nuisance, plan, grid, px, py, modes=2)
            dual, dm, dc = ref.nested(x, y, nuisance, plan, grid, px, py, modes=2, solver='dual')
            close(mean, dm); assert_array_equal(count, dc)
            for f, (split, inner) in enumerate(ref.splits(plan)):
                original = baseline[f]
                assert original['selected'] == dual[f]['selected']
                close(original['selection_means'], dual[f]['selection_means'])
                for candidate, other in zip(original['inner'], dual[f]['inner']):
                    for actual, expected in zip(candidate, other):
                        close(actual['values'], expected['values'])
                        assert_array_equal(actual['flags'], expected['flags'])
                chosen = grid[original['selected']]
                direct = ref.fit(x[split.train], y[split.train], None if nuisance is None else nuisance[split.train], *chosen, px, py)
                assert c2.fingerprint(direct) == c2.fingerprint(original['outer']['model'])
                for block in ('x', 'y', 'z'):
                    if block == 'z' and nuisance is None: continue
                    xx, yy, zz = x.copy(), y.copy(), z.copy()
                    target = dict(x=xx, y=yy, z=zz)[block]
                    target[split.test] += np.arange(target[split.test].size).reshape(target[split.test].shape)+40
                    changed, _, _ = ref.nested(xx, yy, zz if nuisance is not None else None, plan, grid, px, py, 2)
                    assert signature(changed[f]) == signature(original)
                    if block in ('x', 'y'):
                        opposite = 'ys' if block == 'x' else 'xs'
                        assert_array_equal(changed[f]['outer'][opposite], original['outer'][opposite])
                    outer_poison += 1
                if f: continue
                for c, pair in enumerate(grid):
                    for j, hold in enumerate(inner):
                        base = original['inner'][c][j]
                        assert not set(hold.train) & set(split.test) and not set(hold.test) & set(split.test)
                        for block in ('x', 'y', 'z'):
                            if block == 'z' and nuisance is None: continue
                            xx, yy, zz = x.copy(), y.copy(), z.copy()
                            target = dict(x=xx, y=yy, z=zz)[block]
                            target[hold.test] += np.arange(target[hold.test].size).reshape(target[hold.test].shape)+40
                            changed = ref.evaluate_split(xx, yy, zz if nuisance is not None else None,
                                                         hold, pair, px, py, 1, 'primal')
                            assert c2.fingerprint(changed['model']) == c2.fingerprint(base['model'])
                            if block in ('x', 'y'):
                                opposite = 'ys' if block == 'x' else 'xs'
                                assert_array_equal(changed[opposite], base[opposite])
                            inner_poison += 1
    assert (outer_poison, inner_poison) == (40, 150)
    checked('40 outer-test poisons freeze all inner scores/state/selection and refit; 150 inner-validation poisons freeze candidate training state')
    checked('all four ordinary/nuisance/full/PCA nested runs match dual selection and fresh direct outer-training refits')
    # Leakage canaries: deliberately pooled centering/nuisance/PCA/penalty scale differ.
    outer, inner = ref.splits(plan)[0]; hold = inner[0]
    clean = ref.fit(x[hold.train], y[hold.train], z[hold.train], .3, 2, 2, 2)
    pooled = ref.fit(x[outer.train], y[outer.train], z[outer.train], .3, 2, 2, 2)
    for key in ('x_mean', 'zmean', 'x_beta', 'x_pca', 'tau_x', 'lambda_x'):
        assert not np.allclose(clean.state[key], pooled.state[key], rtol=1e-9, atol=1e-10), key
    poisoned = x.copy(); poisoned[hold.train, 0] += np.arange(len(hold.train))*5
    changed = ref.fit(poisoned[hold.train], y[hold.train], z[hold.train], .3, 2, 2, 2)
    assert c2.fingerprint(clean) != c2.fingerprint(changed)
    # Tuning on outer scores is detectable: its candidate ranking responds to outer Y poison.
    altered = y.copy(); altered[outer.test] *= -1
    bad_original = [ref.evaluate_split(x, y, None, outer, p, 2, 2, 1, 'primal')['values'][0] for p in grid]
    bad_changed = [ref.evaluate_split(x, altered, None, outer, p, 2, 2, 1, 'primal')['values'][0] for p in grid]
    close(bad_changed, -np.array(bad_original))
    assert np.ptp(bad_original) > 1e-4 and np.argmax(bad_original) != np.argmax(bad_changed)
    checked('pooled mean/nuisance/PCA/penalty-scale, outer-score selection and training-change positive-control canaries')
    return plan, grid


def boundaries(plan, grid):
    x, y, z, ids, units, labels, order, _ = fixture()
    for a in (-1, np.nan, np.inf, 1e308, '1', True, [1]): reject(lambda a=a: ref.fit(x, y, z, a, 1))
    for candidates in ([], [(1, 1), (1., 1.)], [(1,)], [(1, -1)], [(np.nan, 1)]):
        reject(lambda candidates=candidates: ref.nested(x, y, z, plan, candidates))
    for args in (dict(modes=0), dict(px=-1), dict(py=1.2), dict(solver='regression')):
        reject(lambda args=args: ref.nested(x, y, z, plan, grid, **args))
    reject(lambda: ref.nested(x[:-1], y, z, plan, grid))
    reject(lambda: ref.fit(x, y, z[:-1], 1, 1))
    xx = x.copy(); xx[0, 0] = np.nan; reject(lambda: ref.fit(xx, y, z, 1, 1))
    # Invalid parent-local membership includes outer-test rows, split units and duplicates.
    raw = {name: (list(l), list(o)) for name, l, o in plan.inner}
    outer = ref.splits(plan)[0][0]
    for mutation in ('missing-parent', 'extra-parent', 'outer-rows', 'split-unit', 'empty-fold', 'duplicate-fold'):
        changed = {name: (l.copy(), o.copy()) for name, (l, o) in raw.items()}
        if mutation == 'missing-parent': changed.pop(outer.name)
        if mutation == 'extra-parent': changed['unknown'] = changed[outer.name]
        if mutation == 'outer-rows': changed[outer.name][0].extend(['i0']*len(outer.test))
        if mutation == 'split-unit': changed[outer.name][0][0] = 'i1'
        if mutation == 'empty-fold': changed[outer.name][1].append('empty')
        if mutation == 'duplicate-fold': changed[outer.name][1][1] = 'i0'
        reject(lambda: ref.nested_plan(ids, units, labels, order, changed, subjects=units))
    reject(lambda: ref.nested_plan(ids, units, labels, order, raw, subjects=['one']*48))
    reject(lambda: ref.nested_plan(ids, units, labels, order, raw, sources=['one']*48))
    reject(lambda: ref.nested(x, y, z, replace(plan, inner=plan.inner+(plan.inner[0],)), grid))
    # First declared near-maximum wins; negative correlations are signed; incomplete candidates never win.
    for values, expected in (([[.2, .2], [.2+ref.TIE/2]*2], 0),
                             ([[.2, .2], [.2+ref.TIE*2]*2], 1),
                             ([[-.9, -.9], [.2, .2]], 1),
                             ([[.99, np.nan], [.1, .1]], 1),
                             ([[np.nan], [np.nan]], None)):
        assert ref.select(values)[0] == expected
    # Metric sign/order, failures and complete outer coverage carry over from C2.
    fixed = ['test' if v == order[0] else 'train' for v in labels]
    outer_fixed = c2.grouped_splits(ids, units, fixed, ['train', 'test'], units, fixed=True)
    parents = outer_fixed[0].train; unit_order = list(dict.fromkeys(units[i] for i in parents))
    inside = [f'i{unit_order.index(units[i])%3}' for i in parents]
    fixed_plan = ref.nested_plan(ids, units, fixed, ['train', 'test'], {'test': (inside, ['i0', 'i1', 'i2'])}, units, fixed=True)
    result, mean, count = ref.nested(x, y, z, fixed_plan, grid, modes=5)
    assert len(result) == 1 and np.isnan(mean[3:]).all() and np.all(count[3:] == 0)
    one_mode, _, _ = ref.nested(x, y, z, fixed_plan, grid, modes=1)
    assert signature(result[0]) == signature(one_mode[0]), 'outer mode count must not change tuning'
    xx = x.copy(); xx[:] = 0
    result, mean, count = ref.nested(xx, y, z, plan, grid)
    assert all(v['selected'] is None and v['outer']['failure'] for v in result)
    assert np.isnan(mean).all() and np.all(count == 0)
    # Outer-only nuisance nonestimability cannot cause alternative-grid fallback.
    zz = z.copy(); zz[parents, 0] = 0
    result, mean, count = ref.nested(x, y, zz, fixed_plan, grid)
    assert result[0]['selected'] is not None and 'failure' in result[0]['outer']
    assert np.isnan(mean).all() and np.all(count == 0)
    # Repeated dependent rows stay in unequal-size units; explicit parent mapping survives reorder.
    keep = np.array([i for i in range(48) if i not in (1, 5, 10, 17, 28)])
    uu, ii, ll = ([v[i] for i in keep] for v in (units, ids, labels))
    uneven = plans_for(ii, uu, ll, order)
    result, mean, count = ref.nested(x[keep], y[keep], z[keep], uneven, grid)
    assert np.isfinite(mean).all() and np.all(count == 4)
    differences = []
    for record in result:
        for c, trial in enumerate(record['inner']):
            values = np.array([v['values'][0] for v in trial])
            if np.isfinite(values).all():
                close(record['selection_means'][c], values.mean())
                assert record['selection_count'][c] == len(trial)
                differences.append(abs(values.mean()-np.average(values, weights=[len(v['test']) for v in trial])))
    assert max(differences) > 1e-4, 'unequal-fold row-weighted selection canary must be detectable'
    # Full-rank wide zero-ridge candidates have tied unit roots; exclude the
    # candidate rather than rejecting the whole search or dropping bad folds.
    rng = np.random.default_rng(ref.PROTOCOL['seed']+2)
    wide_x, wide_y = rng.normal(size=(48, 60)), rng.normal(size=(48, 55))
    result, _, _ = ref.nested(wide_x, wide_y, None, plan, [(0, 0), (1, 1)])
    assert all(r['selected'] == 1 and r['selection_count'].tolist() == [0, 3] for r in result)
    checked('ineligible wide zero-ridge candidates retained; unequal inner folds use equal-fold selection')
    checked('invalid penalties/grid/controls/data/parent/identity guards, deterministic signed selection, fixed/unequal folds, missing modes and retained failure coverage')


def legacy(binary):
    """Zero-ridge consistency with existing C2 binaries, not production ridge validation."""
    x, y, z, *_ = fixture()
    with tempfile.TemporaryDirectory(prefix='cca-ridge-contract-') as folder:
        root = Path(folder)
        for nuisance in (None, z):
            for px, py in ((0, 0), (2, 2)):
                args = inputs(root, x, y, z)
                if nuisance is None:
                    at = args.index('-nuisance'); del args[at:at+2]
                args += (['-cca_pca_x', px] if px else [])+(['-cca_pca_y', py] if py else [])
                run(binary, [*args, '-prefix', root/'fit.nii'])
                actual = json.loads((root/'fit.cca.json').read_text())
                model = ref.fit(x, y, nuisance, 0, 0, px, py)
                close(actual['rho'], model.state['rho'])
                for block in ('x', 'y'):
                    close(np.array(actual[block+'_weights']).reshape(model.state[block+'_weights'].shape), model.state[block+'_weights'])
                for p in root.glob('fit.*'): p.unlink()
        for args in (['-method', 'rcca'], ['-ridge_x', '1'], ['-ridge_y', '1'], ['-tune_grid', '0,1'], ['-inner_fold', 'Fold']):
            run(binary, args, good=False)
    checked('four zero-ridge reference fits match explicit existing binary; ridge/tuning CLI remains rejected')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin', type=Path)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    algebra(); plan, grid = leakage(); boundaries(plan, grid)
    if args.bin: legacy(args.bin.resolve(strict=True))
    report = dict(protocol_sha256=ref.PROTOCOL_SHA256, checks=CHECKS,
                  primal_dual_cases=60, outer_poison_cases=40, inner_poison_cases=150, reference_cases=REFERENCE_CASES,
                  maximum_absolute_comparison_error=MAXIMUM, reference_negative_cases=NEGATIVE_CASES, production_ridge_tested=False,
                  production_nested_tuning_tested=False, cli_added=False)
    if args.bin:
        report['binary'] = str(args.bin.resolve(strict=True))
        report['binary_sha256'] = hashlib.sha256(args.bin.read_bytes()).hexdigest()
    if args.report: args.report.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__': main()
