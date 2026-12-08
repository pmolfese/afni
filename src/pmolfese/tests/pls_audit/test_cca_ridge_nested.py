#!/usr/bin/env python3
"""M9a production nested tuning: frozen oracles, leakage and actual provenance.

All candidate evaluation, selection, outer refits and aggregation run in C.
Python supplies explicit plans and independently computes the frozen reference.
The adapter's text input/JSON is non-installed test infrastructure, not replay.
"""
import argparse
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
import cca_heldout_reference as c2
import cca_ridge_reference as ref
from test_cca_ridge import plans_for
from test_cca_heldout import fixture
from test_cli import write_matrix

GRID = [(0., 0.), (.01, .1), (.1, .01), (1., 1.), (10., .1)]


class Audit:
    def __init__(self, driver, root):
        self.driver, self.root = driver, root
        self.calls = self.negatives = self.comparisons = self.models = 0
        self.maximum = 0.

    def close(self, a, b):
        a, b = np.asarray(a, float), np.asarray(b, float)
        assert_allclose(a, b, rtol=ref.PROTOCOL['comparison_rtol'], atol=ref.PROTOCOL['comparison_atol'])
        if a.size and np.isfinite(a-b).any(): self.maximum = max(self.maximum, float(np.nanmax(abs(a-b))))

    def invoke(self, x, y, z, plan, grid=GRID, px=0, py=0, modes=2, action='none',
               good=True, subjects=None, sources=None, inner=None):
        """Write float32 images/table and explicit parent-local plan rows."""
        self.calls += 1
        n, p = x.shape; q = y.shape[1]; nz = 0 if z is None else z.shape[1]
        nx = 4*((p+23)//24); width = nx*6
        full = np.zeros((n, width), np.float32); full[:, :p] = x
        write_matrix(self.root/'input.nii', full, shape=(nx, 3, 2))
        write_matrix(self.root/'mask.nii', np.array([[1]*p+[0]*(width-p)], np.int16), shape=(nx, 3, 2))
        alias = self.root/'alias.nii'
        if not alias.exists(): alias.symlink_to(self.root/'input.nii')
        subjects = plan.units if subjects is None else subjects
        sources = [f'{self.root}/input.nii[{i}]' for i in range(n)] if sources is None else sources
        header = ['ID', 'Subj', 'Unit', 'Fold']+[f'y{j}' for j in range(q)]+[f'z{j}' for j in range(nz)]+['InputFile']
        lines = [' '.join(header)]
        for i in range(n):
            values = list(np.asarray(y[i], np.float32)) + ([] if z is None else list(np.asarray(z[i], np.float32)))
            lines.append(' '.join([plan.row_ids[i], subjects[i], plan.units[i], plan.assignments[i]]+
                                  [format(float(v), '.9g') for v in values]+[sources[i]]))
        (self.root/'table.txt').write_text('\n'.join(lines)+'\n')
        if inner is None:
            splits = ref.splits(plan)
            inner = [(name, [plan.row_ids[i] for i in splits[f][0].train], list(assign), list(levels))
                     for f, (name, assign, levels) in enumerate(plan.inner)]
        lines = [f'{len(inner)} {len(grid)}', ' '.join(format(v, '.17g') for pair in grid for v in pair)]
        for name, ids, assignments, levels in inner:
            lines += [f'{name} {len(ids)} {len(levels)}', ' '.join(levels)]
            lines += [f'{row} {fold}' for row, fold in zip(ids, assignments)]
        (self.root/'inner.txt').write_text('\n'.join(lines)+'\n')
        output = self.root/'result.json'
        output.unlink(missing_ok=True)
        args = [self.driver, self.root/'table.txt', self.root/'mask.nii', output,
                q, nz, px, py, modes, int(plan.fixed), len(plan.order), action, self.root/'inner.txt', *plan.order]
        process = subprocess.run(list(map(str, args)), capture_output=True, text=True)
        assert 'AddressSanitizer' not in process.stderr and 'runtime error:' not in process.stderr, process.stderr
        if not good:
            assert process.returncode > 0 and not output.exists(), process.stderr
            self.negatives += 1
            return None
        assert process.returncode == 0, process.stderr
        result = json.loads(output.read_text())
        assert result['protocol'] == ref.PROTOCOL['protocol']
        for parent in result['parents']:
            for trial in [parent['outer'], *(v for group in parent['inner'] for v in group)]:
                assert trial['model'] == trial['after'], 'bound projection mutated owned model'
        return result

    def model(self, native, expected):
        """Compare all training transforms, scales and identified directions."""
        s = expected.state; self.models += 1
        for key in ('n', 'p', 'q', 'px', 'py', 'df', 'nuisance_rank', 'support_intersection'):
            assert native[key] == s[key], key
        for key in ('objective_roots', 'alpha_x', 'alpha_y', 'tau_x', 'tau_y', 'lambda_x', 'lambda_y',
                    'identifiability_scale', 'zmean', 'zscale'):
            self.close(native[key], s[key])
        self.close(np.array(native['design_projector']).reshape(s['design_projector'].shape), s['design_projector'])
        self.close(native['training_correlations'], s['training_score_correlations'])
        assert_array_equal(np.array(native['flags'])*2, s['flags'])
        for block in ('x', 'y'):
            for part in ('mean', 'beta', 'singular'):
                self.close(np.array(native[block][part]).reshape(s[block+'_'+part].shape), s[block+'_'+part])
            assert native[block]['rank'] == s[block+'_rank']
            assert native[block]['retained'] == s[block+'_retained']
            assert_array_equal(native[block]['excluded'], s[block+'_excluded'])
            pc = np.array(native[block]['pca']).reshape(s[block+'_pca'].shape); target = s[block+'_pca']
            self.close(pc@pc.T, target@target.T)
            if not np.any(s['flags']):
                self.close(np.array(native[block]['weight']).reshape(s[block+'_weights'].shape), s[block+'_weights'])

    def trial(self, actual, expected):
        self.close(actual['values'], expected['values'])
        assert_array_equal(actual['flags'], expected['flags'])
        if 'train' in expected:
            assert_array_equal(actual['train'], expected['train']); assert_array_equal(actual['test'], expected['test'])
        if 'failure' in expected:
            assert actual['status'] in (1, 2, 3) and actual['error']
            assert (actual['model'] is not None) == ('model' in expected)
            if 'model' in expected: self.model(actual['model'], expected['model'])
            return
        assert actual['status'] == 0 and not actual['error']
        self.model(actual['model'], expected['model'])
        if not np.any(expected['model'].state['flags']):
            self.close(np.array(actual['xs']).reshape(expected['xs'].shape), expected['xs'])
            self.close(np.array(actual['ys']).reshape(expected['ys'].shape), expected['ys'])

    def compare(self, result, x, y, z, plan, grid=GRID, px=0, py=0, modes=2, solver='primal'):
        expected, mean, count = ref.nested(x, y, z, plan, grid, px, py, modes, solver)
        self.comparisons += 1
        assert result['sample'] == list(plan.row_ids) and result['unit'] == list(plan.units)
        assert result['assignment'] == list(plan.assignments) and result['levels'] == list(plan.order)
        self.close(result['mean'], mean); assert_array_equal(result['count'], count)
        self.close(np.array(result['grid']).reshape(-1, 2), grid)
        for f, (actual, target) in enumerate(zip(result['parents'], expected)):
            outer, inner = ref.splits(plan)[f]
            assert actual['name'] == target['name']
            assert actual['row_ids'] == [plan.row_ids[i] for i in outer.train]
            assert actual['assignment'] == list(plan.inner[f][1]) and actual['levels'] == list(plan.inner[f][2])
            assert actual['train_units'] == [v.train_units for v in inner]
            assert actual['test_units'] == [v.test_units for v in inner]
            assert actual['selected'] == (-1 if target['selected'] is None else target['selected'])
            self.close(actual['selection_mean'], target['selection_means'])
            assert_array_equal(actual['selection_count'], target['selection_count'])
            for candidate, other in zip(actual['inner'], target['inner']):
                for trial, expected_trial in zip(candidate, other): self.trial(trial, expected_trial)
            self.trial(actual['outer'], target['outer'])
        return expected


def selection_signature(parent):
    """All inner evidence and outer fit, excluding outer-test outcomes."""
    return {key: parent[key] for key in ('name', 'row_ids', 'assignment', 'levels', 'inner', 'selection_mean', 'selection_count', 'selected')} | {'refit': parent['outer']['model']}


def leakage(a):
    x, y, z, ids, units, labels, order, _ = fixture()
    plan = plans_for(ids, units, labels, order)
    outer_poisons = inner_poisons = 0
    for nuisance in (None, z):
        for px, py in ((0, 0), (2, 2)):
            base = a.invoke(x, y, nuisance, plan, px=px, py=py)
            a.compare(base, x, y, nuisance, plan, px=px, py=py)
            a.compare(base, x, y, nuisance, plan, px=px, py=py, solver='dual')
            for f, (outer, inner) in enumerate(ref.splits(plan)):
                for block in ('x', 'y', 'z'):
                    if block == 'z' and nuisance is None: continue
                    xx, yy, zz = x.copy(), y.copy(), z.copy()
                    target = dict(x=xx, y=yy, z=zz)[block]
                    target[outer.test] += np.arange(target[outer.test].size).reshape(target[outer.test].shape)+40
                    current = a.invoke(xx, yy, zz if nuisance is not None else None, plan, px=px, py=py)
                    assert selection_signature(current['parents'][f]) == selection_signature(base['parents'][f])
                    if block in ('x', 'y'):
                        other = 'ys' if block == 'x' else 'xs'
                        assert current['parents'][f]['outer'][other] == base['parents'][f]['outer'][other]
                    a.compare(current, xx, yy, zz if nuisance is not None else None, plan, px=px, py=py)
                    outer_poisons += 1
                if f: continue
                for c, _ in enumerate(GRID):
                    for h, hold in enumerate(inner):
                        for block in ('x', 'y', 'z'):
                            if block == 'z' and nuisance is None: continue
                            xx, yy, zz = x.copy(), y.copy(), z.copy()
                            target = dict(x=xx, y=yy, z=zz)[block]
                            target[hold.test] += np.arange(target[hold.test].size).reshape(target[hold.test].shape)+40
                            current = a.invoke(xx, yy, zz if nuisance is not None else None, plan, px=px, py=py)
                            actual = current['parents'][f]['inner'][c][h]; original = base['parents'][f]['inner'][c][h]
                            assert actual['model'] == original['model']
                            if block in ('x', 'y'):
                                other = 'ys' if block == 'x' else 'xs'
                                assert actual[other] == original[other]
                            a.compare(current, xx, yy, zz if nuisance is not None else None, plan, px=px, py=py)
                            inner_poisons += 1
            # Reference transformations make pooled parent fitting observable.
            outer, inner = ref.splits(plan)[0]
            native = base['parents'][0]['inner'][3][0]['model']
            pooled = ref.fit(x[outer.train], y[outer.train], None if nuisance is None else nuisance[outer.train], 1, 1, px, py)
            assert not np.allclose(native['x']['mean'], pooled.state['x_mean'])
            assert abs(native['tau_x']-pooled.state['tau_x']) > 1e-6
    assert (outer_poisons, inner_poisons) == (40, 150)
    print('PASS production selection/refit/metrics against primal/dual; 40 outer and 150 inner leakage poisons', flush=True)
    return plan


def boundaries(a, plan):
    x, y, z, ids, units, labels, order, _ = fixture()
    fixed = ['test' if v == order[0] else 'train' for v in labels]
    fp = plans_for(ids, units, fixed, ['train', 'test'], fixed=True)
    big = a.invoke(x, y, z, fp, modes=5); a.compare(big, x, y, z, fp, modes=5)
    small = a.invoke(x, y, z, fp, modes=1); a.compare(small, x, y, z, fp, modes=1)
    assert selection_signature(big['parents'][0]) == selection_signature(small['parents'][0])
    assert big['count'][3:] == [0, 0]
    constant = x*0
    failed = a.invoke(constant, y, z, plan); a.compare(failed, constant, y, z, plan)
    assert all(v['selected'] == -1 and v['outer']['status'] == 3 for v in failed['parents'])
    zz = z.copy(); zz[ref.splits(fp)[0][0].train, 0] = 0
    failed = a.invoke(x, y, zz, fp); a.compare(failed, x, y, zz, fp)
    assert failed['parents'][0]['selected'] >= 0 and failed['parents'][0]['outer']['status'] == 2
    # An unrepresentable physical penalty is a retained failed candidate, not
    # metadata rejection or silent substitution of a different penalty.
    grid = [(1e308, 1e308), (1., 1.)]
    failed = a.invoke(x, y, z, plan, grid); a.compare(failed, x, y, z, plan, grid)
    assert all(v['selected'] == 1 and v['selection_count'][0] == 0 for v in failed['parents'])
    keep = np.array([i for i in range(48) if i not in (1, 5, 10, 17, 28)])
    uneven = plans_for([ids[i] for i in keep], [units[i] for i in keep], [labels[i] for i in keep], order)
    current = a.invoke(x[keep], y[keep], z[keep], uneven); a.compare(current, x[keep], y[keep], z[keep], uneven)
    differences = []
    for parent in current['parents']:
        for c, candidate in enumerate(parent['inner']):
            vals = np.array([v['values'][0] for v in candidate], float)
            if np.isfinite(vals).all(): differences.append(abs(parent['selection_mean'][c]-np.average(vals, weights=[len(v['test']) for v in candidate])))
    assert max(differences) > 1e-4
    rng = np.random.default_rng(ref.PROTOCOL['seed']+2)
    wide, wy = rng.normal(size=(48, 60)), rng.normal(size=(48, 55))
    current = a.invoke(wide, wy, None, plan, [(0., 0.), (1., 1.)]); a.compare(current, wide, wy, None, plan, [(0., 0.), (1., 1.)])
    assert all(v['selected'] == 1 and v['selection_count'] == [0, 3] for v in current['parents'])
    # Deterministically tied candidate scores in a scalar problem choose grid entry 0.
    current = a.invoke(x[:, :1], y[:, :1], None, plan, [(3., 8.), (1., 1.), (0., 0.)], modes=1)
    a.compare(current, x[:, :1], y[:, :1], None, plan, [(3., 8.), (1., 1.), (0., 0.)], modes=1)
    assert all(v['selected'] == 0 for v in current['parents'])
    # A full reorder is legal only with aligned matrices, metadata AND parents.
    reverse = plans_for(ids[::-1], units[::-1], labels[::-1], order)
    current = a.invoke(x[::-1], y[::-1], z[::-1], reverse); a.compare(current, x[::-1], y[::-1], z[::-1], reverse)
    print('PASS fixed/unequal/reordered parents, complete coverage, mode-independent selection, candidate failures and outer projection no-fallback', flush=True)


def negatives(a, plan):
    x, y, z, *_ = fixture()
    for action in ('misalign-x', 'misalign-y', 'duplicate-table-row', 'duplicate-x-schema', 'empty-x-schema',
                   'duplicate-y-schema', 'duplicate-z-schema', 'nonfinite-x', 'nonfinite-y',
                   'missing-parent', 'parent-order', 'bad-grid-size'):
        a.invoke(x, y, z, plan, action=action, good=False)
    for grid in ([(-1., 1.)], [(np.nan, 1.)], [(np.inf, 1.)], [(1., 1.), (1., 1.)], [(0., 0.), (-0., 0.)]):
        a.invoke(x, y, z, plan, grid, good=False)
    for kwargs in (dict(px=-1), dict(modes=0), dict(subjects=['one']*48)):
        a.invoke(x, y, z, plan, good=False, **kwargs)
    sources = [f'{a.root}/input.nii[{i}]' for i in range(48)]; sources[3] = f'{a.root}/alias.nii[0]'
    a.invoke(x, y, z, plan, sources=sources, good=False)
    outer = ref.splits(plan)
    raw = [(name, [plan.row_ids[i] for i in outer[f][0].train], list(assign), list(levels)) for f, (name, assign, levels) in enumerate(plan.inner)]
    for mutation in ('parent-name', 'outer-row', 'row-reorder', 'duplicate-row', 'missing-row', 'split-unit', 'empty-fold', 'duplicate-fold', 'unknown-fold'):
        inner = deepcopy(raw); name, ids, assign, levels = inner[0]
        if mutation == 'parent-name': inner[0] = ('unknown', ids, assign, levels)
        if mutation == 'outer-row': ids[0] = plan.row_ids[outer[0][0].test[0]]
        if mutation == 'row-reorder': ids[0], ids[1] = ids[1], ids[0]
        if mutation == 'duplicate-row': ids[1] = ids[0]
        if mutation == 'missing-row': ids.pop(); assign.pop()
        if mutation == 'split-unit': assign[0] = levels[1]
        if mutation == 'empty-fold': levels.append('empty')
        if mutation == 'duplicate-fold': levels[1] = levels[0]
        if mutation == 'unknown-fold': assign[0] = 'unknown'
        a.invoke(x, y, z, plan, inner=inner, good=False)
    for field in ('x', 'y', 'schema', 'zschema', 'levels', 'source', 'table-row', 'subject', 'row-id', 'px', 'modes', 'tol',
                  'grid-value', 'grid-order', 'parent', 'parent-count', 'parent-row', 'inner-order', 'inner-rename',
                  'affine', 'grid', 'unit', 'fold', 'z'):
        result = a.invoke(x, y, z, plan, action='check-'+field)
        assert result['rejected_checks'] == 1
        a.negatives += 1
    for prefix in ('project-', 'inner-project-'):
        for field in ('row', 'schema', 'zschema', 'missing-z', 'parent', 'candidate', 'fold'):
            result = a.invoke(x, y, z, plan, action=prefix+field)
            assert result['rejected_checks'] == 1
            a.negatives += 1
        result = a.invoke(x, y, z, plan, action=prefix+'new-values')
        assert result['rejected_checks'] == 0
    aliases = [f'{a.root}/alias.nii[{i}]' for i in range(48)]
    result = a.invoke(x, y, z, plan, sources=aliases); a.compare(result, x, y, z, plan)
    print(f'PASS {a.negatives} negative input/provenance/projection cases; resolved aliases and new bound values', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--driver', type=Path, required=True)
    parser.add_argument('--alloc-driver', type=Path)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='cca-m9a-nested-') as folder:
        a = Audit(args.driver.resolve(strict=True), Path(folder))
        plan = leakage(a); boundaries(a, plan); negatives(a, plan)
        if args.alloc_driver:
            process = subprocess.run([str(args.alloc_driver.resolve(strict=True)), str(a.root/'table.txt')], capture_output=True, text=True)
            assert process.returncode == 0, process.stdout+process.stderr
            assert 'AddressSanitizer' not in process.stderr and 'runtime error:' not in process.stderr, process.stderr
            print(process.stdout, end='', flush=True)
        report = dict(protocol_sha256=ref.PROTOCOL_SHA256, driver=str(a.driver), driver_sha256=hashlib.sha256(a.driver.read_bytes()).hexdigest(),
                      calls=a.calls, reference_comparisons=a.comparisons, fitted_model_comparisons=a.models, negative_cases=a.negatives,
                      outer_poisons=40, inner_poisons=150, maximum_absolute_comparison_error=a.maximum,
                      production_nested_tuning_tested=True, production_provenance_tested=True, cli_added=False)
        if args.report: args.report.write_text(json.dumps(report, indent=2)+'\n')
        print(json.dumps(report, indent=2))


if __name__ == '__main__': main()
