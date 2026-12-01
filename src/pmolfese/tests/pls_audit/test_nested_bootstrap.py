#!/usr/bin/env python3
"""Independent scalar inversion, exhaustive matching and two-level C replay."""
import argparse
import hashlib
from itertools import permutations
import json
from pathlib import Path

import numpy as np

import calibrate_bootstrap as data
import nested_bootstrap as nested
import oracle
from test_bootstrap import align, run, check_summary


def inputs(blocks):
    """Flatten complete profiles with new destination subject identities."""
    nc = blocks[0].shape[1]
    sizes = [len(b) for b in blocks]
    z = np.concatenate(blocks).reshape(-1, 5)
    ns = sum(sizes)
    ids = [np.repeat(np.arange(ns), nc),
           np.repeat(np.repeat(np.arange(len(sizes)), sizes), nc),
           np.tile(np.arange(nc), ns)]
    return z, [[str(v) for v in row] for row in ids]


def scalar_fit(blocks, mode, norm):
    """Use the original row-based oracle, independently of batched cross code."""
    z, ids = inputs(blocks)
    return oracle.task(z[:, :3], *ids) if mode == 'task' else oracle.behavior(z[:, :3], z[:, 3:], *ids, norm)


def scalar_level(errors, target):
    """Invert quantile inclusion by bisection, without order-statistic algebra."""
    if not np.isfinite(errors).all() or not np.isfinite(target) or target > max(errors):
        return np.inf
    if target <= min(errors):
        return 0.
    low, high = 0., 1.
    for _ in range(55):
        mid = (low+high)/2
        if np.quantile(errors, mid) >= target:
            high = mid
        else:
            low = mid
    return high


def replay(binary, blocks, plans, mode, norm, reference):
    """Replay explicit grouped subject maps through C, including inner parents."""
    z, ids = inputs(blocks)
    sizes = [len(b) for b in blocks]
    ns, nc, nb = sum(sizes), blocks[0].shape[1], len(plans[0])
    offsets = np.cumsum([0]+sizes[:-1])
    source = np.concatenate([a+offset for a, offset in zip(plans, offsets)], axis=1)
    text = ' '.join(map(str, [int(mode == 'task'), int(norm == 'covariance'), len(z), ns, len(sizes), nc, 3, 2, nb, 1, 0]))+'\n'
    text += '\n'.join(' '.join(row) for row in zip(*ids))+'\n'
    text += ' '.join(map(str, z[:, :3].ravel()))+'\n'
    if mode == 'behavior':
        text += ' '.join(map(str, z[:, 3:].ravel()))+'\n'
    text += ' '.join(map(str, source.ravel()))+'\n'
    actual = run(binary, text)
    fits, statuses = [], []
    for draw, (status, rows, values) in actual.items():
        expected_rows = (source[draw, :, None]*nc+np.arange(nc)).ravel()
        np.testing.assert_array_equal(rows, expected_rows)
        sampled = [b[a[draw]] for b, a in zip(blocks, plans)]
        expected_status = 0
        if mode == 'behavior':
            for b in sampled:
                for c in range(nc):
                    if np.any(np.ptp(b[:, c, :3], axis=0) == 0):
                        expected_status = 1
                    elif np.any(np.ptp(b[:, c, 3:], axis=0) == 0):
                        expected_status = 2
                    if expected_status:
                        break
                if expected_status:
                    break
        fit = None
        if not expected_status:
            fit = scalar_fit(sampled, mode, norm)
            if fit['rank'] < reference['rank']:
                expected_status, fit = 3, None
        assert status == expected_status
        if not status:
            np.testing.assert_allclose(values[0], fit['r'].ravel(), rtol=1e-10, atol=1e-12)
            np.testing.assert_allclose(values[1], fit['s'], rtol=1e-10, atol=1e-12)
        fits.append(fit)
        statuses.append(status)
    check_summary(binary, text, reference, fits, statuses, 'cone')
    return len(fits)


def check_scenario(sid, binary):
    """Independent two-level fits, local matching and calibrated region inversion."""
    sc = data.PROTOCOL['scenarios'][sid]
    x, y, groups, _, seed = data.matrices(sc, 0, sid)
    z = np.column_stack([x, y]).astype(float).reshape(len(groups), sc['nc'], 5)
    blocks = [z[groups == g] for g in range(len(sc['sizes']))]
    mode, norm = sc['mode'], sc['norm']
    first, second = nested.index_plan(blocks, 19, 19, seed)
    actual = nested.calibrate(blocks, mode, norm, first, second, batch=4)
    other = nested.calibrate(blocks, mode, norm, first, second, batch=1)
    for key in ('outer_errors', 'outer_levels', 'cutoff', 'outer_flags', 'inner_flags', 'inner_valid_counts'):
        np.testing.assert_allclose(actual[key], other[key], rtol=1e-12, atol=1e-13)
    root = scalar_fit(blocks, mode, norm)
    k = root['rank']
    errors, levels, all_flags = [], [], []
    replays = replay(binary, blocks, first, mode, norm, root) if binary else 0
    for b in range(19):
        parent_blocks = [a[ix[b]] for a, ix in zip(blocks, first)]
        parent = scalar_fit(parent_blocks, mode, norm)
        aligned, flags, _ = align(root, parent, 'u')
        joint = (root['u'][:, :k].T@parent['u']+root['v'][:, :k].T@parent['v'])/2
        chosen = max(permutations(range(parent['rank']), k), key=lambda a: sum(abs(joint[j, s]) for j, s in enumerate(a)))
        outer_error = np.sum((aligned-root['u'][:, :k])**2, axis=0)
        inner_errors = []
        plans = [ix[b] for ix in second]
        if binary and b < 2:
            replays += replay(binary, parent_blocks, plans, mode, norm, parent)
        for i in range(19):
            draw = scalar_fit([a[ix[i]] for a, ix in zip(parent_blocks, plans)], mode, norm)
            inner_u, inner_flags, _ = align(parent, draw, 'u')
            flags |= inner_flags[list(chosen)]
            inner_errors.append(np.sum((inner_u-parent['u'][:, :parent['rank']])**2, axis=0)[list(chosen)])
        inner_errors = np.array(inner_errors)
        errors.append(outer_error)
        levels.append([scalar_level(inner_errors[:, j], outer_error[j]) for j in range(k)])
        all_flags.append(flags)
    np.testing.assert_allclose(actual['outer_errors'], errors, rtol=1e-10, atol=1e-13)
    np.testing.assert_allclose(actual['outer_levels'], levels, rtol=1e-10, atol=1e-13)
    np.testing.assert_array_equal(actual['flags'], np.bitwise_or.reduce(all_flags, axis=0))
    # Independently invert the empirical outer coverage step function.
    for j in range(k):
        q = min((t for t in np.array(levels)[:, j] if sum(np.array(levels)[:, j] <= t) >= .95*19), default=np.inf)
        assert actual['level'][j] == q or np.isclose(actual['level'][j], q, atol=1e-12)
        if actual['valid'][j]:
            np.testing.assert_allclose(actual['cutoff'][j], 1-np.quantile(np.array(errors)[:, j], q)/2, atol=1e-12)
    print('PASS independent nested oracle:', sc['name'], replays, 'C refits', flush=True)


def match_edges():
    """Rank loss, partial/full ties, ambiguous signs, swaps and varying ranks."""
    crosses = [np.diag([1., .5, .2]), np.diag([1., .5, 0.]),
               np.diag([1., 0., 0.]), np.eye(3), np.diag([1., .5, .5])]
    refs, draws = [], []
    for r in crosses:
        for d in crosses+[np.zeros((3, 3)), -r, r[:, ::-1]]:
            refs.append(oracle.decompose(r))
            draws.append(oracle.decompose(d))
    def stack(items):
        return {**{key: np.array([a[key] for a in items]) for key in ('u', 's', 'v', 'rank')}, 'status': np.zeros(len(items), dtype=int)}
    batch_ref, batch_draw = stack(refs), stack(draws)
    # Opposing U and V signs make every joint dot zero (ambiguous orientation).
    batch_draw['u'] = np.concatenate([batch_draw['u'], batch_ref['u'][:1]])
    for key in ('v', 's', 'rank', 'status'):
        extra = -batch_ref[key][:1] if key == 'v' else batch_ref[key][:1]
        batch_draw[key] = np.concatenate([batch_draw[key], extra])
    batch_ref = {key: np.concatenate([a, a[:1]]) for key, a in batch_ref.items()}
    values, _, flags, statuses = nested.match_pairs(batch_ref, batch_draw)
    assert (flags[-1] == 4).all()
    for i, (ref, draw) in enumerate(zip(refs, draws)):
        k = ref['rank']
        if draw['rank'] < k:
            assert statuses[i] == 3 and (flags[i, :k] == 8).all()
        else:
            expected, expected_flags, _ = align(ref, draw, 'u')
            np.testing.assert_array_equal(flags[i, :k], expected_flags)
            np.testing.assert_allclose(values[i, :, :k], expected, atol=1e-14)


def failure_edges(binary):
    """A bad inner draw invalidates its parent and final mode, without omission."""
    rng = np.random.default_rng(310)
    blocks = [rng.normal(size=(8, 1, 5)).astype(np.float32).astype(float)]
    first = [np.tile(np.arange(8), (3, 1))]
    second = [np.tile(np.arange(8), (3, 3, 1))]
    ordinary = nested.calibrate(blocks, 'behavior', 'covariance', first, second)
    assert ordinary['valid'].all()
    np.testing.assert_array_equal(ordinary['cutoff'], 1)
    np.testing.assert_array_equal(ordinary['level'], 0)
    for level in ('outer', 'inner'):
        a, b = [first[0].copy()], [second[0].copy()]
        if level == 'outer':
            a[0][1] = 0
        else:
            b[0][1, 1] = 0
        bad = nested.calibrate(blocks, 'behavior', 'covariance', a, b)
        assert (bad['flags'] == 8).all() and not bad['valid'].any()
        assert np.isnan(bad['bounds']).all()
        assert bad[level+'_status_counts'][1] >= 1
        if binary:
            replay(binary, blocks, a if level == 'outer' else [b[0][1]], 'behavior', 'covariance', scalar_fit(blocks, 'behavior', 'covariance'))
    # Retained X can vary while a selected subset has constant Y; rank loss
    # without any constant input column is a distinct status.
    yconstant = blocks[0].copy()
    yconstant[:4, 0, 3:] = 1
    rankloss = blocks[0].copy()
    rankloss[:4, 0] = np.arange(4)[:, None]*np.arange(1, 6)[None]
    for sample, code in ((yconstant, 2), (rankloss, 3)):
        b = [second[0].copy()]
        b[0][1, 1] = np.tile(np.arange(4), 2)
        bad = nested.calibrate([sample], 'behavior', 'covariance', first, b)
        assert (bad['flags'] == 8).all() and bad['inner_status_counts'][code] == 1
        if binary:
            replay(binary, [sample], [b[0][1]], 'behavior', 'covariance', scalar_fit([sample], 'behavior', 'covariance'))
    # Nonfinite inputs are hard errors, never silently replaced or redrawn.
    for value in (np.nan, np.inf):
        bad = blocks[0].copy(); bad[0, 0, 0] = value
        try:
            nested.calibrate([bad], 'behavior', 'covariance', first, second)
        except ValueError:
            pass
        else:
            raise AssertionError('nonfinite input accepted')
    bad = [second[0].copy()]; bad[0][0, 0, 0] = 8
    try:
        nested.calibrate(blocks, 'behavior', 'covariance', first, bad)
    except ValueError:
        pass
    else:
        raise AssertionError('out-of-group index accepted')


def partial_ties(binary):
    """End-to-end partial ties invalidate only tied modes at either level.

    Four centered condition profiles permit three task modes. Subject zero
    has a tied trailing spectrum; the other seven give an untied root mean.
    Sampling subject zero exclusively creates a tie without rank loss.
    """
    h = np.linalg.qr(np.array([[-1., -1., -1.], [1., -1., -1.],
                              [0., 2., -1.], [0., 0., 3.]]))[0]
    x = np.repeat((h@np.diag([2., 1., .25]))[None], 8, axis=0)
    x[0] = h@np.diag([2., .5, .5])
    blocks = [np.concatenate([x, np.zeros((8, 4, 2))], axis=2).astype(np.float32).astype(float)]
    first = [np.tile(np.arange(8), (3, 1))]
    second = [np.tile(np.arange(8), (3, 3, 1))]
    for level in ('outer', 'inner'):
        a, b = [first[0].copy()], [second[0].copy()]
        if level == 'outer':
            a[0][1] = 0
        else:
            b[0][1, 1] = 0
        result = nested.calibrate(blocks, 'task', 'covariance', a, b)
        assert result['flags'][0] == 0
        assert result['valid'][0]
        assert (result['flags'][1:] & 2).all()
        assert not result['valid'][1:].any()
        assert np.isnan(result['bounds'][:, :, 1:]).all()
        if level == 'outer':
            assert (result['inner_flags'][1, 1:] & 1).all()
        else:
            assert not result['outer_flags'].any()
        if binary:
            replay(binary, blocks, a if level == 'outer' else [b[0][1]],
                   'task', 'covariance', scalar_fit(blocks, 'task', 'covariance'))
            if level == 'outer':
                parent = [blocks[0][a[0][1]]]
                replay(binary, parent, [b[0][1]], 'task', 'covariance',
                       scalar_fit(parent, 'task', 'covariance'))


def stress_reference():
    """Check accumulated two-level flags against scalar small-sample refits.

    Continuous and discrete complete repeated profiles exercise failures in
    multiple cells. Every inner fit is evaluated against its own parent rank,
    not the original rank. Failed parents invalidate the final summaries.
    """
    rng = np.random.default_rng(2026120109)
    refits = 0
    for discrete in (False, True):
        for mode, norm in (('behavior', 'correlation'), ('behavior', 'covariance'), ('task', 'covariance')):
            blocks = [rng.normal(size=(n, 3, 5)) for n in (4, 6)]
            if discrete:
                blocks = [np.round(b) for b in blocks]
            # Keep the original behavioral feature set fixed. Each feature
            # varies in each original cell by construction, with no redraw.
            for b in blocks:
                b[0] = -2; b[-1] = 2
            root = scalar_fit(blocks, mode, norm)
            first, second = nested.index_plan(blocks, 19, 19, 931)
            actual = nested.calibrate(blocks, mode, norm, first, second)
            k = root['rank']
            def refit(sample, parent):
                if mode == 'behavior':
                    for block in sample:
                        for c in range(3):
                            if np.any(np.ptp(block[:, c, :3], axis=0) == 0):
                                return None
                            if np.any(np.ptp(block[:, c, 3:], axis=0) == 0):
                                return None
                fit = scalar_fit(sample, mode, norm)
                return fit if fit['rank'] >= parent['rank'] else None
            expected = np.zeros(k, dtype=int)
            for b in range(19):
                parent_blocks = [a[ix[b]] for a, ix in zip(blocks, first)]
                parent = refit(parent_blocks, root)
                refits += 1
                if parent is None:
                    expected |= 8
                    continue
                aligned, flags, _ = align(root, parent, 'u')
                expected |= flags
                joint = (root['u'][:, :k].T@parent['u']+root['v'][:, :k].T@parent['v'])/2
                chosen = max(permutations(range(parent['rank']), k), key=lambda a: sum(abs(joint[j, s]) for j, s in enumerate(a)))
                inner_flags = np.zeros(k, dtype=int)
                for i in range(19):
                    sampled = [a[ix[b, i]] for a, ix in zip(parent_blocks, second)]
                    fit = refit(sampled, parent)
                    refits += 1
                    if fit is None:
                        inner_flags |= 8
                    else:
                        _, flags, _ = align(parent, fit, 'u')
                        inner_flags |= flags[list(chosen)]
                np.testing.assert_array_equal(actual['inner_flags'][b], inner_flags)
                expected |= inner_flags
            np.testing.assert_array_equal(actual['flags'], expected)
            assert actual['outer_status_counts'].sum() == 19
            assert actual['inner_status_counts'].sum() == 19*19
            assert np.isnan(actual['bounds'][:, :, expected != 0]).all()
    print('PASS small/discrete two-level scalar stress:', refits, 'independent refits')


def gates():
    """Missing cases, >1% undefined, and strong undercoverage cannot pass."""
    from calibrate_nested import report_results, PROTOCOL
    assert not report_results([], 2000)['passed']
    records = []
    for sc in PROTOCOL['scenarios']:
        width = 2*len(sc['sizes'])*sc['nc']*(2 if sc['mode'] == 'behavior' else 1)
        for did in range(2000):
            records.append(dict(scenario=sc['name'], dataset=did, usable=[1]*width,
                                covered=[1]*width, region_usable=[1, 1], region_covered=[1, 1],
                                calibrated_level=[.95, .95], mode_flags=[0, 0], tail_unresolved=[0, 0],
                                outer_status_counts=[499, 0, 0, 0], inner_status_counts=[499*199, 0, 0, 0]))
    assert report_results(records, 2000)['passed']
    assert not report_results(records+[records[0]], 2000)['passed']
    for r in records[:21]:
        r['usable'] = [0]*len(r['usable']); r['covered'] = [0]*len(r['covered'])
        r['region_usable'] = [0, 0]; r['region_covered'] = [0, 0]
    result = report_results(records, 2000)
    assert not result['passed'] and result['regions'][0]['undefined_flags'] == 2
    for r in records[:200]:
        r['usable'] = [1]*len(r['usable']); r['covered'] = [0]*len(r['covered'])
        r['region_usable'] = [1, 1]; r['region_covered'] = [0, 0]
    result = report_results(records, 2000)
    assert not result['passed'] and result['regions'][0]['undercoverage_flags'] == 2


def audit_confirmation(directory):
    """Recount saved outcomes and test gates with exact binomial tests.

    This deliberately does not call the report generator or its beta-quantile
    calculation. Also check all fit counts, validity reasons, source hashes,
    and the geometric implication that region coverage covers coordinates.
    """
    from scipy.stats import binomtest
    directory = Path(directory)
    protocol = json.loads((directory/'protocol.json').read_text())
    report = json.loads((directory/'report.json').read_text())
    records = [json.loads(line) for line in (directory/'datasets.jsonl').read_text().splitlines()]
    n = protocol['actual_datasets']
    outer, inner = protocol['actual_outer_draws'], protocol['actual_inner_draws']
    assert len(records) == n*6
    assert len({(r['scenario'], r['dataset']) for r in records}) == n*6
    for name, digest in protocol['source_sha256'].items():
        assert hashlib.sha256((directory/'sources'/name).read_bytes()).hexdigest() == digest
    assert report['failures'] == [r for r in records if 'failure' in r]
    for r in records:
        if 'failure' in r:
            continue
        assert sum(r['outer_status_counts']) == outer
        assert sum(r['inner_status_counts']) == outer*inner
        assert max(r['inner_valid_draws']) <= outer*inner
        width = len(r['usable'])//2
        for i, j in enumerate(r['observed_mode_for_truth']):
            good = not (r['mode_flags'][j] or r['tail_unresolved'][j] or r['accounting_flags'][i])
            assert r['region_usable'][i] == good
            assert r['usable'][i*width:(i+1)*width] == [int(good)]*width
            if r['region_covered'][i]:
                assert all(r['covered'][i*width:(i+1)*width])
        assert all(c <= u for c, u in zip(r['covered'], r['usable']))
    passed = not report['failures']
    for sc in protocol['scenarios']:
        rows = [r for r in records if r['scenario'] == sc['name']]
        assert sorted(r['dataset'] for r in rows) == list(range(n))
        good = [r for r in rows if 'failure' not in r]
        for kind, prefix, family in (('coordinates', '', 74), ('regions', 'region_', 12)):
            entry = next(r for r in report[kind] if r['name'] == sc['name'])
            usable = np.sum([r[prefix+'usable'] for r in good], axis=0)
            covered = np.sum([r[prefix+'covered'] for r in good], axis=0)
            np.testing.assert_array_equal(entry['usable'], usable)
            np.testing.assert_array_equal(entry['covered'], covered)
            rejected = sum(binomtest(int(u-c), int(u), .05, alternative='greater').pvalue < .01/family
                           for c, u in zip(covered, usable) if u)
            undefined = int(sum(n-usable > .01*n))
            assert rejected == entry['undercoverage_flags']
            assert undefined == entry['undefined_flags']
            passed = passed and not rejected and not undefined
    assert report['complete'] and report['passed'] == passed
    print('PASS independent report accounting and exact-binomial gates:', len(records), 'datasets; gate passed:', passed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin')
    parser.add_argument('--confirmation', help='Audit a completed frozen run instead of rerunning numerical tests')
    args = parser.parse_args()
    if args.confirmation:
        audit_confirmation(args.confirmation)
        return
    binary = Path(args.bin).resolve(strict=True) if args.bin else None
    data.PROTOCOL['seed'] = 2026120109
    with np.errstate(all='raise'):
        match_edges()
        failure_edges(binary)
        partial_ties(binary)
        stress_reference()
        gates()
        cases = np.array([[[0.], [1.], [1.], [2.]], [[0.], [0.], [0.], [0.]]])
        for target in (-1., 0., .3, 1., 1.2, 2., 3.):
            got = nested.required_levels(cases, np.full((2, 1), target))
            want = [[scalar_level(a[:, 0], target)] for a in cases]
            np.testing.assert_allclose(got, want, atol=1e-14)
        # Too few tail draws stays undefined; numerical flag and tail failure
        # are separately reported. A single numerically bad draw cannot hide
        # below the empirical 5% coverage tail.
        out = nested.finalize(np.ones((20, 1)), np.full((20, 1), np.inf), np.array([0]), np.array([[1.], [0.]]))
        assert out['tail_unresolved'][0] and not out['valid'][0] and np.isnan(out['bounds']).all()
        out = nested.finalize(np.ones((20, 1)), np.full((20, 1), .95), np.array([4]), np.array([[1.], [0.]]))
        assert not out['valid'][0] and not out['tail_unresolved'][0]
        # Invert 95% coverage, not 100%: all numerical fits here are valid,
        # but the largest required level cannot be resolved empirically.
        # That infinity remains in the ordered sample, beyond its 19th item.
        errors = np.linspace(0, 1, 20)[:, None]
        levels = np.r_[np.linspace(.1, .9, 19), np.inf][:, None]
        out = nested.finalize(errors, levels, np.array([0]), np.array([[1.], [0.]]))
        assert out['valid'][0] and not out['tail_unresolved'][0]
        np.testing.assert_allclose(out['level'], [.9], atol=1e-14)
        np.testing.assert_allclose(out['cutoff'], [.55], atol=1e-14)
        np.testing.assert_allclose(out['bounds'][:, :, 0],
                                   [[.55, -np.sqrt(1-.55**2)], [1., np.sqrt(1-.55**2)]], atol=1e-14)
        for sid in range(6):
            check_scenario(sid, binary)
    print('PASS nested inversion, both-level degeneracy, batch invariance and six-scenario scalar oracle')


if __name__ == '__main__':
    main()
