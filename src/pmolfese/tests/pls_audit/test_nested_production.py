#!/usr/bin/env python3
"""Production C nested cones versus the frozen NumPy construction on identical indices."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import numpy as np
import calibrate_bootstrap as data
import nested_bootstrap as reference
from test_nested_bootstrap import inputs


def check(binary, blocks, mode, norm, first, second):
    """Replay original float data and both local subject plans without RNG differences."""
    expected = reference.calibrate(blocks, mode, norm, first, second)
    z, ids = inputs(blocks)
    sizes = [len(b) for b in blocks]
    offsets = np.cumsum([0]+sizes[:-1])
    outer = np.concatenate([a+g for a, g in zip(first, offsets)], axis=-1)
    inner = np.concatenate([a+g for a, g in zip(second, offsets)], axis=-1)
    nb, ni = inner.shape[:2]
    text = ' '.join(map(str, [int(mode == 'task'), int(norm == 'covariance'), len(z), sum(sizes), len(sizes), blocks[0].shape[1], 3, 2, nb, 1, 0]))+'\n'
    text += '\n'.join(' '.join(row) for row in zip(*ids))+'\n'
    text += ' '.join(map(str, z[:, :3].ravel()))+'\n'
    if mode == 'behavior':
        text += ' '.join(map(str, z[:, 3:].ravel()))+'\n'
    text += ' '.join(map(str, outer.ravel()))+'\n'+str(ni)+'\n'
    text += ' '.join(map(str, inner.ravel()))+'\n'
    proc = subprocess.run([str(binary)], input=text, text=True, capture_output=True,
                          env={**os.environ, 'PLS_AUDIT_NESTED': '1'})
    assert proc.returncode == 0, proc.stderr
    rows = [np.fromstring(row, sep=' ') for row in proc.stdout.splitlines()]
    k, nu, actual_inner = rows[0].astype(int)
    assert actual_inner == ni
    np.testing.assert_array_equal(rows[1], expected['flags'])
    numeric = expected['flags'] == 0
    # Production does not report an empirical-tail failure for a mode that
    # already has no numerically identified calibration target.
    np.testing.assert_array_equal(rows[2], expected['tail_unresolved'] & numeric)
    assert np.isnan(rows[3][~numeric]).all()
    np.testing.assert_allclose(rows[3][numeric], expected['level'][numeric], rtol=1e-9, atol=1e-11)
    np.testing.assert_allclose(rows[4], expected['cutoff'], rtol=1e-9, atol=1e-11)
    np.testing.assert_allclose(np.array(rows[5:7]).reshape(2, nu, k), expected['bounds'], rtol=1e-9, atol=1e-11)
    np.testing.assert_array_equal(rows[7].reshape(nu, k), np.broadcast_to(expected['valid'], (nu, k)))
    np.testing.assert_array_equal(rows[8].reshape(nb, 4).sum(axis=0), expected['inner_status_counts'])
    # There is no usable observed-mode assignment for a failed outer parent.
    # All of its inner intervals are explicitly invalid, although every fit
    # is still evaluated and counted above.
    valid_parent = ~(expected['outer_flags'] == 8).any(axis=1)
    actual_flags = rows[9].reshape(nb, k)
    actual_counts = rows[10].reshape(nb, k)
    np.testing.assert_array_equal(actual_flags[valid_parent], expected['inner_flags'][valid_parent])
    np.testing.assert_array_equal(actual_counts[valid_parent], expected['inner_valid_counts'][valid_parent])
    assert (actual_flags[~valid_parent] == 8).all()
    assert (actual_counts[~valid_parent] == 0).all()
    return int(expected['valid'].sum())


def general_rank(binary):
    """A six-feature/four-Y case exceeds the batched prototype's rank limit.

    Expected fits and both levels of matching are computed independently by
    the row-based scalar oracle, with bisection of the inner quantiles.
    """
    from itertools import permutations
    import oracle
    from test_bootstrap import align
    from test_nested_bootstrap import scalar_level
    rng = np.random.default_rng(835)
    ns, p, q, nb, ni = 40, 6, 4, 39, 39
    x = rng.normal(size=(ns, p)).astype(np.float32).astype(float)
    y = (.5*x[:, :q]+rng.normal(size=(ns, q))).astype(np.float32).astype(float)
    ids = [list(map(str, range(ns))), ['0']*ns, ['0']*ns]
    first = rng.integers(ns, size=(nb, ns)); second = rng.integers(ns, size=(nb, ni, ns))
    root = oracle.behavior(x, y, *ids, 'covariance'); assert root['rank'] == 4
    k = root['rank']; errors = []; levels = []; all_flags = np.zeros(k, dtype=int)
    for b in range(nb):
        bx, by = x[first[b]], y[first[b]]
        parent = oracle.behavior(bx, by, *ids, 'covariance')
        aligned, flags, _ = align(root, parent, 'u'); all_flags |= flags
        joint = (root['u'].T@parent['u']+root['v'].T@parent['v'])/2
        chosen = max(permutations(range(k)), key=lambda a: sum(abs(joint[j, src]) for j, src in enumerate(a)))
        error = np.sum((aligned-root['u'])**2, axis=0); inner_errors = []
        for i in range(ni):
            fit = oracle.behavior(bx[second[b, i]], by[second[b, i]], *ids, 'covariance')
            inner_u, flags, _ = align(parent, fit, 'u'); all_flags |= flags[list(chosen)]
            inner_errors.append(np.sum((inner_u-parent['u'])**2, axis=0)[list(chosen)])
        errors.append(error); inner_errors = np.array(inner_errors)
        levels.append([scalar_level(inner_errors[:, j], error[j]) for j in range(k)])
    expected = reference.finalize(np.array(errors), np.array(levels), all_flags, root['u'])
    assert expected['valid'].any(), 'general-rank case must exercise a finite region'
    text = ' '.join(map(str, [0, 1, ns, ns, 1, 1, p, q, nb, 1, 0]))+'\n'
    text += '\n'.join(' '.join(row) for row in zip(*ids))+'\n'
    for a in (x, y, first):
        text += ' '.join(map(str, a.ravel()))+'\n'
    text += str(ni)+'\n'+' '.join(map(str, second.ravel()))+'\n'
    proc = subprocess.run([str(binary)], input=text, text=True, capture_output=True,
                          env={**os.environ, 'PLS_AUDIT_NESTED': '1'})
    assert proc.returncode == 0, proc.stderr
    rows = [np.fromstring(row, sep=' ') for row in proc.stdout.splitlines()]
    np.testing.assert_array_equal(rows[1], expected['flags'])
    np.testing.assert_allclose(rows[3], expected['level'], rtol=1e-9, atol=1e-11)
    np.testing.assert_allclose(rows[4], expected['cutoff'], rtol=1e-9, atol=1e-11)
    np.testing.assert_allclose(np.array(rows[5:7]).reshape(2, q, k), expected['bounds'], rtol=1e-9, atol=1e-11)
    np.testing.assert_array_equal(rows[7].reshape(q, k), np.broadcast_to(expected['valid'], (q, k)))
    print('PASS independent rank-four/six-feature nested oracle', flush=True)


def forced_degeneracies(binary):
    """Check complete/partial failures and identified zero-width directions."""
    rng = np.random.default_rng(310)
    blocks = [rng.normal(size=(8, 1, 5)).astype(np.float32).astype(float)]
    first = [np.tile(np.arange(8), (3, 1))]
    second = [np.tile(np.arange(8), (3, 3, 1))]
    assert check(binary, blocks, 'behavior', 'covariance', first, second) == 2
    for level in ('outer', 'inner'):
        a, b = [first[0].copy()], [second[0].copy()]
        if level == 'outer':
            a[0][1] = 0
        else:
            b[0][1, 1] = 0
        assert check(binary, blocks, 'behavior', 'covariance', a, b) == 0
    for kind in ('constant_y', 'rank_loss'):
        block = blocks[0].copy()
        if kind == 'constant_y':
            block[:4, 0, 3:] = 1
        else:
            block[:4, 0] = np.arange(4)[:, None]*np.arange(1, 6)[None]
        b = [second[0].copy()]; b[0][1, 1] = np.tile(np.arange(4), 2)
        assert check(binary, [block], 'behavior', 'covariance', first, b) == 0
    h = np.linalg.qr(np.array([[-1., -1., -1.], [1., -1., -1.],
                              [0., 2., -1.], [0., 0., 3.]]))[0]
    x = np.repeat((h@np.diag([2., 1., .25]))[None], 8, axis=0)
    x[0] = h@np.diag([2., .5, .5])
    task = [np.concatenate([x, np.zeros((8, 4, 2))], axis=2).astype(np.float32).astype(float)]
    for level in ('outer', 'inner'):
        a, b = [first[0].copy()], [second[0].copy()]
        if level == 'outer':
            a[0][1] = 0
        else:
            b[0][1, 1] = 0
        assert check(binary, task, 'task', 'covariance', a, b) == 1
    print('PASS production zero-width, both-level constant/rank failures and partial ties', flush=True)


def confirmation_case(job):
    """Use archived dataset/plan seeds; verify defined and undefined outcomes."""
    binary, sid, did, nb, ni = job
    data.PROTOCOL['seed'] = 2026120110
    sc = data.PROTOCOL['scenarios'][sid]
    x, y, groups, _, seed = data.matrices(sc, did, sid)
    z = np.column_stack([x, y]).astype(float).reshape(len(groups), sc['nc'], 5)
    blocks = [z[groups == g] for g in range(len(sc['sizes']))]
    first, second = reference.index_plan(blocks, nb, ni, seed)
    valid = check(binary, blocks, sc['mode'], sc['norm'], first, second)
    return dict(scenario=sc['name'], dataset=did, valid_modes=valid)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin', required=True)
    parser.add_argument('--outer', type=int, default=499)
    parser.add_argument('--inner', type=int, default=199)
    parser.add_argument('--confirmation', help='Select fixed regular and adverse cases from the saved research confirmation')
    parser.add_argument('--report')
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    binary = Path(args.bin).resolve(strict=True)
    if args.confirmation:
        root = Path(args.confirmation)
        protocol = json.loads((root/'protocol.json').read_text())
        assert protocol['seed'] == 2026120110 and not protocol['smoke']
        rows = [json.loads(line) for line in (root/'datasets.jsonl').read_text().splitlines()]
        jobs = []
        for sid, sc in enumerate(data.PROTOCOL['scenarios']):
            cases = [r for r in rows if r['scenario'] == sc['name']]
            selected = {0, 1, 2, 3, 4, 1999}
            selected.update(r['dataset'] for r in cases if any(r['mode_flags']))
            for predicate in (lambda r: any(r['tail_unresolved']),
                              lambda r: not all(r['region_usable']),
                              lambda r: r['observed_mode_for_truth'] != [0, 1]):
                selected.update([r['dataset'] for r in cases if predicate(r)][:3])
            jobs.extend((binary, sid, did, protocol['outer_draws'], protocol['inner_draws']) for did in sorted(selected))
        with ProcessPoolExecutor(args.workers) as pool:
            results = list(pool.map(confirmation_case, jobs))
        report = dict(binary=str(binary), cases=results, datasets=len(results),
                      outer_refits=len(results)*protocol['outer_draws'],
                      inner_refits=len(results)*protocol['outer_draws']*protocol['inner_draws'],
                      scope='Production/prototype numerical parity on regular, all numerical-flagged, tail-unresolved and mode-swapped archived cases; not a new coverage estimate')
        if args.report:
            Path(args.report).write_text(json.dumps(report, indent=2)+'\n')
        print('PASS archived production/prototype parity:', len(results), 'datasets;', report['inner_refits'], 'inner refits')
        return
    data.PROTOCOL['seed'] = 2026120110
    valid = 0
    for sid, sc in enumerate(data.PROTOCOL['scenarios']):
        x, y, groups, _, seed = data.matrices(sc, 0, sid)
        z = np.column_stack([x, y]).astype(float).reshape(len(groups), sc['nc'], 5)
        blocks = [z[groups == g] for g in range(len(sc['sizes']))]
        first, second = reference.index_plan(blocks, args.outer, args.inner, seed)
        valid += check(binary, blocks, sc['mode'], sc['norm'], first, second)
        print('PASS production nested:', sc['name'], args.outer, 'x', args.inner, flush=True)
    # Small/discrete profiles stress both levels; do not redraw failed samples.
    rng = np.random.default_rng(319)
    for mode in ('behavior', 'task'):
        for discrete in (False, True):
            blocks = [rng.normal(size=(n, 3, 5)).astype(np.float32).astype(float) for n in (4, 6)]
            if discrete:
                blocks = [np.round(b) for b in blocks]
            for b in blocks:
                b[0] = -2; b[-1] = 2
            first, second = reference.index_plan(blocks, 19, 19, 931)
            check(binary, blocks, mode, 'covariance', first, second)
    general_rank(binary)
    forced_degeneracies(binary)
    print('PASS production/prototype nested parity;', valid, 'valid regular-case modes; small/discrete failures retained')


if __name__ == '__main__':
    main()
