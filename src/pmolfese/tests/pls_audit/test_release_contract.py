#!/usr/bin/env python3
"""Small synthetic release contract: declared schemas and undefined-value encoding.

Uses existing PLS NIfTI/table helpers. No downloaded data or shared test-harness
changes are needed. Run with an explicitly rebuilt --bin executable.
"""
import argparse
import json
from pathlib import Path
import struct
import tempfile

import numpy as np
from test_cli import read_map, run, table, write_matrix


def audit(binary, root):
    """Verify all text column declarations, JSON finiteness and map intent."""
    rng = np.random.default_rng(2026120109)
    n, nc = 12, 3
    x = rng.normal(size=(n*nc, 24)).astype(np.float32)
    y = (.5*x[:, :2]+rng.normal(size=(n*nc, 2))).astype(np.float32)
    xf, tf, mask = root/'x.nii', root/'table.txt', root/'mask.nii'
    write_matrix(xf, x); write_matrix(mask, np.array([[1]*3+[0]*21], np.int16))
    table(tf, xf, y, [f's{i}' for i in np.repeat(np.arange(n), nc)], ['g']*(n*nc),
          [f'c{i}' for i in np.tile(np.arange(nc), n)])
    results = []
    for name, options in (
            ('percentile', ['-bootstrap', '19']),
            ('cone', ['-bootstrap', '19', '-bootstrap_interval', 'cone']),
            ('nested', ['-bootstrap', '19', '-bootstrap_interval', 'nested', '-bootstrap_inner', '19']),
            ('nested_numerical_failure', ['-bootstrap', '19', '-bootstrap_interval', 'nested',
                                          '-bootstrap_inner', '19', '-bootstrap_gap_tol', '.9']),
            ('nested_small_tail', ['-bootstrap', '2', '-bootstrap_interval', 'nested', '-bootstrap_inner', '2'])):
        stem = root/name
        run(binary, ['-method', 'pls', '-mode', 'behavior', '-behav', 'y0,y1', '-dataTableFile', tf,
                     '-mask', mask, '-prefix', str(stem)+'.nii.gz', '-bootstrap_seed', '42']+options)
        def reject_constant(value):
            raise AssertionError('nonstandard JSON number: '+value)
        meta = json.loads(Path(str(stem)+'.json').read_text(), parse_constant=reject_constant)
        assert meta['schema_version'] == 1 and meta['mask_method'] == 'explicit'
        assert meta['fit_threads'] == 1 and meta['inference'] is None
        checked = []
        for path in sorted(root.glob(name+'.*.1D')):
            lines = path.read_text().splitlines()
            declarations = [line for line in lines if line.startswith('# Columns:')]
            assert len(declarations) == 1, path
            columns = declarations[0].split(':', 1)[1].split()
            values = np.loadtxt(path, ndmin=2)
            assert values.shape[1] == len(columns), (path.name, columns, values.shape)
            checked.append(path.name)
        for suffix in ('.mask', '.valid', '.salience', '.bsr', '.boot_se', '.bsr_valid'):
            values, header = read_map(str(stem)+suffix+'.nii.gz')
            assert np.isfinite(values).all(), suffix
            assert struct.unpack_from('<h', header, 68)[0] == 0, suffix
        intervals = np.loadtxt(str(stem)+'.boot_y.1D', ndmin=2)
        valid = intervals[:, 6].astype(bool)
        assert np.isfinite(intervals[valid, 4:6]).all()
        assert np.isnan(intervals[~valid, 4:6]).all()
        bsr = read_map(str(stem)+'.bsr.nii.gz')[0]
        bsr_valid = read_map(str(stem)+'.bsr_valid.nii.gz')[0].astype(bool)
        assert not bsr[~bsr_valid].any()
        if name.startswith('nested'):
            info = meta['bootstrap']['y_intervals']
            k = meta['rank']; flags = np.array(info['numerical_flags']); tail = np.array(info['tail_unresolved'])
            assert np.array_equal(intervals[:, 9].reshape(-1, k), np.broadcast_to(flags, (meta['ncell']*2, k)))
            assert np.array_equal(valid.reshape(-1, k), np.broadcast_to((flags == 0) & (tail == 0), (meta['ncell']*2, k)))
            for j, value in enumerate(info['calibrated_level']):
                if flags[j]:
                    assert value is None and tail[j] == 0
                    assert np.isnan(intervals[j::k, 10]).all()
                elif tail[j]:
                    assert value is None and np.isposinf(intervals[j::k, 10]).all()
                else:
                    assert 0 <= value <= 1
            if name == 'nested_numerical_failure':
                assert flags.any() and not valid.any()
            if name == 'nested_small_tail':
                assert tail.any(), 'fixture must exercise unresolved empirical support'
        results.append(dict(case=name, text_schemas=checked, undefined_coordinates=int((~valid).sum())))
    help_text = run(binary, ['-help']).stdout
    assert '-bootstrap_load nested.txt -bootstrap_interval nested' in help_text
    assert '199 \\\n      -bootstrap_seed' in help_text
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bin', type=Path, required=True)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args(); binary = args.bin.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix='pls-release-contract-') as tmp:
        cases = audit(binary, Path(tmp))
    if args.report:
        args.report.write_text(json.dumps(dict(binary=str(binary), cases=cases, passed=True), indent=2)+'\n')
    print('PASS release schemas, numerical/tail undefined values, metadata and executable examples:', len(cases), 'cases')


if __name__ == '__main__':
    main()
