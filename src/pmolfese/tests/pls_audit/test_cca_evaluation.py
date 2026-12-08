#!/usr/bin/env python3
"""C2 integrated grouped evaluation: real row/schema binding and leakage tests."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np
from numpy.testing import assert_array_equal
from scipy.linalg import hadamard
import cca_heldout_reference as ref
from test_cca_heldout import fixture, close
from test_cli import run, write_matrix


class Audit:
    def __init__(self, driver, root):
        self.driver, self.root = driver, root
        self.calls = 0
        self.negative = 0
        self.maximum = 0.

    def invoke(self, x, y, z, ids, units, assignments, order, px=0, py=0, modes=2,
               fixed=False, subjects=None, sources=None, action='none', good=True, contains=None):
        """Write original float input values with explicit row IDs and grouping."""
        self.calls += 1
        n, p = x.shape; q = y.shape[1]; nz = 0 if z is None else z.shape[1]
        assert p <= 24
        full = np.zeros((n, 24), np.float32); full[:, :p] = x
        write_matrix(self.root/'input.nii', full)
        write_matrix(self.root/'mask.nii', np.array([[1]*p+[0]*(24-p)], np.int16))
        alias = self.root/'alias.nii'
        if not alias.exists(): alias.symlink_to(self.root/'input.nii')
        subjects = units if subjects is None else subjects
        sources = [f'{self.root}/input.nii[{i}]' for i in range(n)] if sources is None else sources
        header = ['ID', 'Subj', 'Unit', 'Fold']+[f'y{j}' for j in range(q)]+[f'z{j}' for j in range(nz)]+['InputFile']
        lines = [' '.join(header)]
        for i in range(n):
            values = list(np.asarray(y[i], np.float32)) + ([] if z is None else list(np.asarray(z[i], np.float32)))
            lines.append(' '.join([ids[i], subjects[i], units[i], assignments[i]]+[format(float(v), '.9g') for v in values]+[sources[i]]))
        (self.root/'table.txt').write_text('\n'.join(lines)+'\n')
        output = self.root/f'result{self.calls}.json'
        run(self.driver, [self.root/'table.txt', self.root/'mask.nii', output,
                          q, nz, px, py, modes, int(fixed), len(order), action, *order], good=good, contains=contains)
        if not good:
            self.negative += 1
            assert not output.exists()
            return None
        result = json.loads(output.read_text())
        for fold in result['folds']: assert fold['model'] == fold['after'], 'bound projection changed model state'
        return result

    def compare(self, result, x, y, z, ids, units, assignments, order, px=0, py=0, modes=2, fixed=False):
        plans = ref.grouped_splits(ids, units, assignments, order, subjects=units, fixed=fixed)
        expected, mean, count = ref.evaluate(x, y, z, plans, px, py, modes)
        assert result['sample'] == ids and result['unit'] == units and result['assignment'] == assignments
        assert result['levels'] == order
        assert_array_equal(result['count'], count)
        close(np.array(result['mean'], float), mean)
        for actual, target, split in zip(result['folds'], expected, plans):
            assert actual['name'] == split.name
            assert_array_equal(actual['train'], split.train); assert_array_equal(actual['test'], split.test)
            assert (actual['train_units'], actual['test_units']) == (split.train_units, split.test_units)
            close(np.array(actual['values'], float), target['values'])
            if 'failure' in target:
                assert actual['status'] in (1, 2) and actual['error'] and all(f == 32 for f in actual['flags'])
                continue
            assert actual['status'] == 0 and not actual['error']
            assert_array_equal(actual['flags'], target['flags'])
            s = target['model'].state; native = actual['model']; k = len(s['rho'])
            close(native['rho'], s['rho']); assert native['df'] == s['df']
            assert native['forced'] == s['forced']
            for block in ('x', 'y'):
                close(native[block]['mean'], s[block+'_mean'])
                close(np.array(native[block]['beta']).reshape(s[block+'_beta'].shape), s[block+'_beta'])
                assert_array_equal(native[block]['excluded'], s[block+'_excluded'])
                # Individually tied/zero modes have nonunique bases. Their
                # subspaces/undefined metric flags, not coordinate signs, bind.
                if not np.any(s['flags']):
                    got = np.array(actual[block+'s']).reshape(-1, k)
                    close(got, target[block+'s'])
                    self.maximum = max(self.maximum, float(np.max(abs(got-target[block+'s']))))
        return expected


def numeric_and_leakage(a):
    x, y, z, ids, units, labels, order, plans = fixture()
    for nz in (None, z):
        for px, py in ((0, 0), (2, 2)):
            base = a.invoke(x, y, nz, ids, units, labels, order, px, py)
            a.compare(base, x, y, nz, ids, units, labels, order, px, py)
            for f, split in enumerate(plans):
                for block in ('x', 'y', 'z'):
                    if block == 'z' and nz is None: continue
                    xx, yy, zz = x.copy(), y.copy(), z.copy()
                    target = dict(x=xx, y=yy, z=zz)[block]
                    target[split.test] += np.arange(target[split.test].size).reshape(target[split.test].shape)+40
                    changed = a.invoke(xx, yy, zz if nz is not None else None, ids, units, labels, order, px, py)
                    assert changed['folds'][f]['model'] == base['folds'][f]['model']
                    if block == 'x': assert changed['folds'][f]['ys'] == base['folds'][f]['ys']
                    if block == 'y': assert changed['folds'][f]['xs'] == base['folds'][f]['xs']
                    assert any(changed['folds'][j]['model'] != base['folds'][j]['model'] for j in range(4) if j != f)
                    a.compare(changed, xx, yy, zz if nz is not None else None, ids, units, labels, order, px, py)
    print('PASS 16 baseline folds and 40 integrated held-out X/Y/Z poisons; C metrics and aggregation', flush=True)
    reverse = a.invoke(x, y, z, ids, units, labels, order, action='reverse')
    a.compare(reverse, x[::-1], y[::-1], z[::-1], ids[::-1], units[::-1], labels[::-1], order)
    assert reverse['table_row'] == list(range(len(x)))[::-1]
    assert reverse['brick'] == list(range(len(x)))[::-1]
    fixed = ['test' if v == order[0] else 'train' for v in labels]
    result = a.invoke(x, y, z, ids, units, fixed, ['train', 'test'], fixed=True)
    a.compare(result, x, y, z, ids, units, fixed, ['train', 'test'], fixed=True)
    # Unequal grouping units with an unequal fixed partition; row-weighted fit.
    uneven = [f'u{i}' for i in range(48)]; uneven[1:4] = ['u0']*3
    result = a.invoke(x, y, z, ids, uneven, fixed, ['train', 'test'], fixed=True,
                      subjects=uneven, good=False, contains='unit split')
    uneven = [f'u{i}' for i in range(48)]; uneven[1:3] = ['u0']*2
    result = a.invoke(x, y, z, ids, uneven, fixed, ['train', 'test'], fixed=True)
    a.compare(result, x, y, z, ids, uneven, fixed, ['train', 'test'], fixed=True)
    unequal_folds = ['f0' if i < 6 else 'f1' if i < 15 else 'f2' if i < 30 else 'f3' for i in range(48)]
    result = a.invoke(x, y, z, ids, units, unequal_folds, order)
    a.compare(result, x, y, z, ids, units, unequal_folds, order)
    values = np.array([f['values'][0] for f in result['folds']])
    sizes = np.array([len(f['test']) for f in result['folds']])
    assert abs(np.average(values, weights=sizes)-result['mean'][0]) > 1e-4
    xs = np.concatenate([np.array(f['xs']).reshape(len(f['test']), -1)[:, 0] for f in result['folds']])
    ys = np.concatenate([np.array(f['ys']).reshape(len(f['test']), -1)[:, 0] for f in result['folds']])
    assert abs(np.corrcoef(xs, ys)[0, 1]-result['mean'][0]) > 1e-4
    print('PASS reordered sampleset/table mapping, fixed holdout and unequal-size groups', flush=True)
    print('PASS unequal fold sizes reject row-weighted and pooled-score aggregation canaries', flush=True)


def negatives(a):
    x, y, z, ids, units, labels, order, _ = fixture()
    args = (x, y, z, ids, units, labels, order)
    for action in ('misalign-x', 'misalign-y', 'duplicate-table-row', 'duplicate-x-schema',
                   'duplicate-y-schema', 'duplicate-z-schema', 'empty-x-schema', 'nonfinite-x', 'nonfinite-y'):
        a.invoke(*args, action=action, good=False)
    a.invoke(x, y, z, ids, units, ['f1']+labels[1:], order, good=False, contains='unit split')
    a.invoke(x, y, z, ids, units, labels, order+['empty'], good=False, contains='nonempty')
    a.invoke(x, y, z, ids, units, ['unknown']+labels[1:], order, good=False, contains='unknown')
    a.invoke(x, y, z, ids, units, labels, ['f0', 'f0', 'f2', 'f3'], good=False, contains='duplicate')
    a.invoke(*args, subjects=['same']*48, good=False, contains='subject identity')
    a.invoke(*args, fixed=True, good=False, contains='train/test')
    a.invoke(*args, px=-1, good=False, contains='controls')
    a.invoke(*args, modes=0, good=False, contains='controls')
    badids = ids.copy(); badids[1] = badids[0]
    a.invoke(x, y, z, badids, units, labels, order, good=False)
    sources = [f'{a.root}/input.nii[{i}]' for i in range(48)]
    sources[3] = f'{a.root}/alias.nii[0]'
    a.invoke(*args, sources=sources, good=False, contains='source selection crosses')
    # Same canonical source selection is legal inside one declared unit.
    sources[3] = f'{a.root}/input.nii[3]'; sources[1] = f'{a.root}/alias.nii[0]'
    a.invoke(*args, sources=sources)
    sources = [f'{a.root}/input.nii[{i}]' for i in range(48)]
    sources[0] = f'{a.root}/alias.nii[0]'
    a.invoke(*args, sources=sources, action='mismatched-affine', good=False, contains='affine mismatch')
    a.invoke(*args, sources=sources, action='mismatched-grid', good=False, contains='grid mismatch')
    small = ['test' if u == 'u0' else 'train' for u in units]
    a.invoke(x, y, z, ids, units, small, ['train', 'test'], fixed=True, good=False, contains='two training and test units')
    actions = ('check-x', 'check-y', 'check-nuisance', 'check-schema', 'check-zschema', 'check-levels',
               'check-source', 'check-table-row', 'check-subject', 'check-row-id', 'check-px', 'check-modes',
               'check-tol', 'check-unit', 'check-fold', 'check-affine', 'check-grid', 'project-row', 'project-schema', 'project-zschema',
               'project-missing-z', 'project-fold')
    for action in actions:
        result = a.invoke(*args, action=action)
        assert result['rejected_checks'] == 1
        a.compare(result, *args)
        a.negative += 1
    for action in ('project-new-values', 'project-new-z'):
        result = a.invoke(*args, action=action)
        a.compare(result, *args)  # New projection must not overwrite stored results.
    print('PASS invalid input/identity/fold/schema guards, resolved aliases and 22 provenance/projection rejections', flush=True)


def degenerate(a):
    x, y, z, ids, units, labels, order, plans = fixture()
    train, test = plans[0].train, plans[0].test
    for name in ('failed-fit', 'all-failed', 'missing-mode', 'constant-test', 'nonestimable'):
        xx, yy, zz = x.copy(), y.copy(), None
        if name == 'failed-fit': xx[train] = 0
        if name == 'all-failed': xx[:] = 0
        if name == 'missing-mode': xx[train, 1:] = 0
        if name == 'constant-test': xx[test] = 1
        if name == 'nonestimable':
            zz = z.copy(); zz[train, 0] = 0
        result = a.invoke(xx, yy, zz, ids, units, labels, order)
        a.compare(result, xx, yy, zz, ids, units, labels, order)
        assert result['mean'][1] is None
        if name in ('failed-fit', 'nonestimable'): assert result['folds'][0]['status']
        if name == 'all-failed': assert result['count'] == [0, 0]
    h = hadamard(16).astype(float)[:, 1:]
    iid = [f'r{i}' for i in range(32)]; uu = [f'u{i//2}' for i in range(32)]
    ll = ['train']*16+['test']*16; oo = ['train', 'test']
    for name, xx, yy in [('tied', np.vstack((h[:, :2], h[:, :2])), np.vstack((h[:, :2], h[:, :2]))),
                         ('zero', np.tile(h[:, :1], (2, 1)), np.tile(h[:, 1:2], (2, 1))),
                         ('negative-unit', np.tile(h[:, :1], (2, 1)), np.vstack((h[:, :1], -h[:, :1])))]:
        result = a.invoke(xx, yy, None, iid, uu, ll, oo, fixed=True)
        a.compare(result, xx, yy, None, iid, uu, ll, oo, fixed=True)
        if name == 'negative-unit': close(result['mean'][0], -1)
    # Two independent held-out rows are insufficient for a defined metric.
    keep = list(range(16))+[16, 17]
    xx = np.tile(h[:, :1], (2, 1))[keep]; yy = xx.copy()
    us = [f'u{i//2}' for i in range(16)]+['testA', 'testB']
    result = a.invoke(xx, yy, None, [iid[i] for i in keep], us, ['train']*16+['test']*2, oo, fixed=True)
    assert result['folds'][0]['flags'] == [8, 9] and result['count'] == [0, 0]
    print('PASS failed/undefined folds, missing/tied/zero/unit modes, constant scores, non-estimable Z and small tests', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--driver', type=Path, required=True)
    parser.add_argument('--alloc-driver', type=Path)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    driver = args.driver.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix='cca-evaluation-') as tmp:
        a = Audit(driver, Path(tmp))
        numeric_and_leakage(a); negatives(a); degenerate(a)
        allocation_result = None
        if args.alloc_driver:
            x, y, z, ids, units, labels, order, _ = fixture()
            a.invoke(x, y, z, ids, units, labels, order)
            allocation_result = run(args.alloc_driver.resolve(strict=True), [a.root/'table.txt']).stdout.strip()
            print(allocation_result, flush=True)
    report = dict(protocol_sha256=ref.PROTOCOL_SHA256, driver=str(driver),
                  driver_sha256=hashlib.sha256(driver.read_bytes()).hexdigest(),
                  evaluations=a.calls, negative_cases=a.negative, maximum_absolute_score_error=a.maximum,
                  production_grouped_evaluation_metrics_and_binding_tested=True)
    report['allocation_failure_result'] = allocation_result
    if args.report: args.report.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
    main()
