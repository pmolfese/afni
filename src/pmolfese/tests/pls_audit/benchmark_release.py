#!/usr/bin/env python3
"""Reproducible end-to-end PLS timing record, with output validation.

Runs two explicit builds on identical synthetic inputs and replayed resampling
indices. This is a workload record, not an optimization/speedup claim. Setup,
oracle validation and warm-up runs are excluded from timing; process startup,
input, fitting and output are included. No performance pass/fail threshold.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy as np
import oracle
from test_cli import check_fit, read_map, run, table, write_matrix
from test_task_cli import verify


def compare(reference, actual):
    """Require text/map agreement, including NaNs and exact validity/status."""
    for first in sorted(reference.parent.glob(reference.name+'.*.1D')):
        second = Path(str(actual)+first.name[len(reference.name):])
        # Same tolerance as the existing nested cross-build CLI audit.
        np.testing.assert_allclose(np.loadtxt(second), np.loadtxt(first), rtol=1e-9, atol=1e-11)
    for first in sorted(reference.parent.glob(reference.name+'.*.nii.gz')):
        second = Path(str(actual)+first.name[len(reference.name):])
        a, b = read_map(first)[0], read_map(second)[0]
        if '.valid.' in first.name or '.mask.' in first.name or '.bsr_valid.' in first.name:
            np.testing.assert_array_equal(a, b)
        else:
            # The maps are float32; two independently rounded results may differ
            # by one ULP. Use the existing task reconstruction tolerance.
            np.testing.assert_allclose(a, b, rtol=2e-7, atol=2e-7)


def measured(command, log, env):
    """Measure one child with wait4; ru_maxrss is per-child, never cumulative."""
    start = time.perf_counter()
    with log.open('w') as stream:
        proc = subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT, env=env)
        _, status, usage = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(status)
    elapsed = time.perf_counter()-start
    assert proc.returncode == 0, (command, log)
    rss_bytes = usage.ru_maxrss*(1 if sys.platform == 'darwin' else 1024)
    return dict(wall_seconds=elapsed, peak_rss_mib=rss_bytes/2**20,
                user_seconds=usage.ru_utime, system_seconds=usage.ru_stime)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--make-bin', type=Path, required=True)
    parser.add_argument('--cmake-bin', type=Path, required=True)
    parser.add_argument('--build-info', type=Path, required=True, help='JSON recording compiler versions and build flags')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    root = args.out.resolve(); root.mkdir(parents=True, exist_ok=False)
    binaries = {kind: getattr(args, kind+'_bin').resolve(strict=True) for kind in ('make', 'cmake')}
    env = {**os.environ, 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1',
           'VECLIB_MAXIMUM_THREADS': '1', 'AFNI_DECONFLICT': 'NO'}
    report = dict(protocol='m6_synthetic_timing_v1', seed=2026120111, repetitions=3,
                  platform=platform.platform(), python=sys.version, numpy=np.__version__,
                  cpu=platform.processor(), build_info=json.loads(args.build_info.read_text()),
                  binaries={k: dict(path=str(v), sha256=hashlib.sha256(v.read_bytes()).hexdigest()) for k,v in binaries.items()},
                  threads={k: env[k] for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')},
                  scope='synthetic end-to-end timings; no speedup, coverage or whole-brain scaling claim',
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), cases=[])
    (root/'protocol.json').write_text(json.dumps(report, indent=2)+'\n')
    rng = np.random.default_rng(report['seed'])
    p = 1024; mask = np.ones(p, bool); shape = (16, 8, 8)
    maskfile = root/'mask.nii'; write_matrix(maskfile, mask[None].astype(np.int16), shape=shape)
    for mode, n, nc in (('behavior', 64, 1), ('task', 32, 3)):
        subjects = [f's{s}' for s in np.repeat(np.arange(n), nc)]
        groups = ['g']*(n*nc); conditions = [f'c{c}' for c in np.tile(np.arange(nc), n)]
        weights = rng.normal(size=(3, p))
        if mode == 'behavior':
            y = rng.normal(size=(n, 3)).astype(np.float32)
            x = (y @ (np.array([3., 1., .3])[:, None]*weights)+rng.normal(size=(n, p))).astype(np.float32)
        else:
            y = np.zeros((n*nc, 0), np.float32)
            effects = np.array([[2., .5, 0.], [-2., .5, 0.], [0., -1., 0.]]) @ weights
            x = (effects[np.tile(np.arange(nc), n)]+rng.normal(size=(n*nc, p))).astype(np.float32)
        xf, tf = root/(mode+'.nii'), root/(mode+'.txt')
        write_matrix(xf, x, shape=shape); table(tf, xf, y, subjects, groups, conditions)
        common = ['-method', 'pls', '-mode', mode, '-mask', str(maskfile), '-dataTableFile', str(tf)]
        if mode == 'behavior': common += ['-behav', 'y0,y1,y2']
        for method, options in (('fit', []), ('percentile', ['-bootstrap', '99']),
                                ('nested', ['-bootstrap', '39', '-bootstrap_interval', 'nested', '-bootstrap_inner', '39'])):
            case = dict(mode=mode, method=method, subjects=n, rows=n*nc, features=p, options=options, runs=[])
            reference = root/(mode+'_'+method+'_reference')
            index = root/(mode+'_'+method+'_indices.txt')
            generate = options+(['-bootstrap_seed', '42', '-bootstrap_save', str(index)] if options else [])
            run(binaries['make'], common+generate+['-prefix', str(reference)+'.nii.gz'])
            if mode == 'behavior':
                check_fit(reference, oracle.behavior(x, y, subjects, groups, conditions), subjects, groups, conditions, mask)
            else:
                verify(reference, x, subjects, groups, conditions, mask)
            replay = [] if not options else ['-bootstrap_load', str(index)]
            if method == 'nested': replay += ['-bootstrap_interval', 'nested']
            # Check both builds on the same mapping before measuring. Keep the
            # reference's degeneracy/undefined metadata in the report.
            for kind, binary in binaries.items():
                warm = root/(mode+'_'+method+'_'+kind+'_warm')
                run(binary, common+replay+['-prefix', str(warm)+'.nii.gz']); compare(reference, warm)
            meta = json.loads(Path(str(reference)+'.json').read_text())
            case['bootstrap'] = meta.get('bootstrap')
            for rep in range(report['repetitions']):
                # Alternate build order to reduce a fixed ordering bias.
                order = list(binaries) if rep % 2 == 0 else list(reversed(binaries))
                for kind in order:
                    stem = root/(mode+'_'+method+'_'+kind+'_'+str(rep))
                    command = [str(binaries[kind])]+common+replay+['-prefix', str(stem)+'.nii.gz']
                    measurement = measured(command, Path(str(stem)+'.log'), env)
                    compare(reference, stem)
                    case['runs'].append(dict(build=kind, repetition=rep, command=command, **measurement))
            case['summary'] = {kind: {key: dict(median=float(np.median([r[key] for r in case['runs'] if r['build'] == kind])),
                                                   min=min(r[key] for r in case['runs'] if r['build'] == kind),
                                                   max=max(r[key] for r in case['runs'] if r['build'] == kind))
                                     for key in ('wall_seconds', 'peak_rss_mib')} for kind in binaries}
            report['cases'].append(case)
            (root/'report.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
            print('PASS', mode, method, case['summary'], flush=True)
    report['passed'] = True
    (root/'report.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
