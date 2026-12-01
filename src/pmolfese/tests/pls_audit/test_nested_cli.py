#!/usr/bin/env python3
"""Nested CLI replay, interval diagnostics, unchanged outer BSRs and rejection paths."""
import argparse
import json
from pathlib import Path
import tempfile
import numpy as np
import calibrate_bootstrap as data
import nested_bootstrap as reference
from test_cli import write_matrix, table, run, read_map


def audit(binary, root, other=None):
    """Six designs use saved CLI-generated plans for prototype comparison."""
    data.PROTOCOL['seed'] = 2026120109
    serial = 0
    for sid, sc in enumerate(data.PROTOCOL['scenarios']):
        x, y, groups, _, _ = data.matrices(sc, 0, sid)
        nc, ns = sc['nc'], len(groups)
        xf, tf, mf = root/'x.nii', root/'table.txt', root/'mask.nii'
        fullx = np.zeros((len(x), 24), np.float32); fullx[:, :3] = x
        # Behavioral nesting must retain the original feature-exclusion map.
        retained = 4 if sid == 0 else 3
        if sid == 0:
            fullx[:, 3] = 7
        write_matrix(xf, fullx); write_matrix(mf, np.array([[1]*retained+[0]*(24-retained)], np.int16))
        table(tf, xf, y, [f's{i}' for i in np.repeat(np.arange(ns), nc)],
              [f'g{i}' for i in np.repeat(groups, nc)], [f'c{i}' for i in np.tile(np.arange(nc), ns)])
        def invoke(extra, good=True, contains=None, exe=binary):
            nonlocal serial
            serial += 1; stem = root/f'fit{serial}'
            args = ['-method', 'pls', '-mode', sc['mode'], '-mask', mf, '-dataTableFile', tf,
                    '-prefix', str(stem)+'.nii.gz']
            if sc['mode'] == 'behavior':
                args += ['-behav', 'y0,y1', '-normalization', sc['norm']]
            run(exe, args+extra, good, contains)
            if not good:
                assert not list(root.glob(stem.name+'.*'))
            return stem
        plan, copy = root/f'plan{sid}.txt', root/f'copy{sid}.txt'
        stem = invoke(['-bootstrap', '59', '-bootstrap_seed', '42', '-bootstrap_interval', 'nested',
                       '-bootstrap_inner', '79', '-bootstrap_save', plan])
        lines = plan.read_text().splitlines()
        assert lines[0].startswith('3dPLS_BOOTSTRAPS 2 ')
        first = np.array([[int(x)-1 for x in l.split()[2:]] for l in lines if l.startswith('draw ')])
        second = np.array([[int(x)-1 for x in l.split()[3:]] for l in lines if l.startswith('inner ')]).reshape(59, 79, ns)
        z = np.column_stack([x, y]).astype(float).reshape(ns, nc, 5)
        blocks, a, b = [], [], []
        for g in range(len(sc['sizes'])):
            positions = np.flatnonzero(groups == g)
            blocks.append(z[positions]); a.append(first[:, positions]-positions[0]); b.append(second[:, :, positions]-positions[0])
        expected = reference.calibrate(blocks, sc['mode'], sc['norm'], a, b)
        meta = json.loads(Path(str(stem)+'.json').read_text())['bootstrap']
        info = meta['y_intervals']; k = len(expected['flags'])
        assert info['method'] == 'nested_cone_projection_linear_type7'
        assert info['inner_draws_per_outer'] == 79
        np.testing.assert_array_equal(info['numerical_flags'], expected['flags'])
        np.testing.assert_array_equal(info['tail_unresolved'], expected['tail_unresolved'] & (expected['flags'] == 0))
        intervals = np.loadtxt(str(stem)+'.boot_y.1D', ndmin=2)
        np.testing.assert_allclose(intervals[:, 4:6].T.reshape(2, -1, k), expected['bounds'], rtol=1e-9, atol=1e-11)
        np.testing.assert_array_equal(intervals[:, 6].reshape(-1, k), np.broadcast_to(expected['valid'], (len(intervals)//k, k)))
        inner = np.loadtxt(str(stem)+'.bootstrap_inner.1D', ndmin=2).reshape(59, k, 9)
        np.testing.assert_array_equal(inner[:, :, 4], expected['inner_flags'])
        np.testing.assert_array_equal(inner[:, :, 2], expected['inner_valid_counts'])
        np.testing.assert_array_equal(inner[:, 0, 5:].sum(axis=0), expected['inner_status_counts'])
        replay = invoke(['-bootstrap_load', plan, '-bootstrap_interval', 'nested', '-bootstrap_save', copy])
        assert plan.read_bytes() == copy.read_bytes()
        for suffix in ('.bootstrap.1D', '.bootstrap_draws.1D', '.boot_y.1D', '.bootstrap_inner.1D'):
            assert Path(str(stem)+suffix).read_bytes() == Path(str(replay)+suffix).read_bytes()
        # Same seed gives the identical outer ensemble, independent of I.
        ordinary_plan = root/f'ordinary{sid}.txt'
        ordinary = invoke(['-bootstrap', '59', '-bootstrap_seed', '42', '-bootstrap_interval', 'cone', '-bootstrap_save', ordinary_plan])
        for suffix in ('.bsr.nii.gz', '.boot_se.nii.gz', '.bsr_valid.nii.gz'):
            np.testing.assert_array_equal(read_map(str(stem)+suffix)[0], read_map(str(ordinary)+suffix)[0])
        for suffix in ('.bootstrap.1D', '.bootstrap_draws.1D'):
            assert Path(str(stem)+suffix).read_bytes() == Path(str(ordinary)+suffix).read_bytes()
        if other:
            cross = invoke(['-bootstrap_load', plan, '-bootstrap_interval', 'nested'], exe=other)
            np.testing.assert_allclose(np.loadtxt(str(cross)+'.boot_y.1D'), intervals, rtol=1e-9, atol=1e-11)
            np.testing.assert_array_equal(np.loadtxt(str(cross)+'.bootstrap_inner.1D'), inner.reshape(-1, 9))
        invoke(['-bootstrap', '19', '-bootstrap_inner', '5'], False, 'requires generated nested')
        invoke(['-bootstrap', '19', '-bootstrap_interval', 'nested', '-bootstrap_inner', '1'], False)
        invoke(['-bootstrap_load', plan], False, 'two-level file')
        invoke(['-bootstrap_load', ordinary_plan, '-bootstrap_interval', 'nested'], False, 'two-level file')
        invoke(['-bootstrap_load', plan, '-bootstrap_interval', 'nested', '-bootstrap_inner', '79'], False)
        invoke(['-bootstrap', '2147483647', '-bootstrap_interval', 'nested', '-bootstrap_inner', '199'], False, 'overflow')
        invoke(['-bootstrap', '100000', '-bootstrap_interval', 'nested', '-bootstrap_inner', '199'], False, 'budget')
        bad = root/'corrupt.txt'
        edited = lines.copy(); position = next(i for i, line in enumerate(edited) if line.startswith('inner '))
        fields = edited[position].split(); fields[-1] = str(ns+1); edited[position] = ' '.join(fields)
        bad.write_text('\n'.join(edited)+'\n')
        invoke(['-bootstrap_load', bad, '-bootstrap_interval', 'nested'], False)
        bad.write_text('\n'.join(lines[:-1])+'\n')
        invoke(['-bootstrap_load', bad, '-bootstrap_interval', 'nested'], False)
        print('PASS nested CLI:', sc['name'], flush=True)
    help_text = run(binary, ['-help']).stdout
    for phrase in ('tail_unresolved', 'bootstrap_inner', 'destination', 'numerical', 'infinity'):
        assert phrase in help_text


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin', required=True); parser.add_argument('--compare-bin')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='pls-nested-cli-') as tmp:
        audit(Path(args.bin).resolve(strict=True), Path(tmp),
              Path(args.compare_bin).resolve(strict=True) if args.compare_bin else None)
    print('PASS nested CLI prototype bounds, two-level replay, BSR parity and rejected invalid requests')


if __name__ == '__main__':
    main()
