#!/usr/bin/env python3
"""Run the focused PLS release audit without modifying shared test/build files.

Supply explicitly rebuilt Make and CMake executables and adapter directories.
Every check is retained; failures return nonzero after the remaining checks.
This audits numerical/CLI contracts, not the full Monte Carlo coverage family,
Linux, public data or the unrelated whole-repository test suite.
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
import scipy


AUDIT = Path(__file__).resolve().parent
REPO = AUDIT.parents[3]


def commands(binary, adapters):
    """All existing focused contracts plus nested and evaluation audits."""
    result = [('unit_pls', [str(adapters/'thd_pls_unit')]),
              ('oracle_svd', [sys.executable, str(AUDIT/'run_all.py'), '--svd-bin', str(adapters/'thd_linalg_unit')])]
    for name in ('test_cli', 'test_task_cli', 'test_permutation_cli', 'test_null_cli', 'test_evaluation_cli', 'test_nested_cli', 'test_release_contract'):
        result.append((name, [sys.executable, str(AUDIT/(name+'.py')), '--bin', str(binary)]))
    for interval in ('percentile', 'cone'):
        for name, exe, extra in (
                ('test_bootstrap', adapters/'thd_pls_bootstrap_audit', []),
                ('test_bootstrap_calibration', adapters/'thd_pls_bootstrap_audit', ['--draws', '499']),
                ('test_bootstrap_cli', binary, [])):
            result.append((name+'_'+interval, [sys.executable, str(AUDIT/(name+'.py')), '--bin', str(exe), '--interval', interval]+extra))
    result.append(('permutation_calibration_smoke', [sys.executable, str(AUDIT/'test_calibration.py'), '--bin', str(adapters/'thd_pls_calibration')]))
    result.append(('nested_production', [sys.executable, str(AUDIT/'test_nested_production.py'), '--bin', str(adapters/'thd_pls_bootstrap_audit')]))
    result.append(('nested_independent', [sys.executable, str(AUDIT/'test_nested_bootstrap.py'), '--bin', str(adapters/'thd_pls_bootstrap_audit')]))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for kind in ('make', 'cmake'):
        parser.add_argument('--'+kind+'-bin', type=Path, required=True)
        parser.add_argument('--'+kind+'-adapters', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    out = args.out.resolve(); out.mkdir(parents=True, exist_ok=False)
    binaries = {kind: getattr(args, kind+'_bin').resolve(strict=True) for kind in ('make', 'cmake')}
    adapters = {kind: getattr(args, kind+'_adapters').resolve(strict=True) for kind in binaries}
    env = {**os.environ, 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'VECLIB_MAXIMUM_THREADS': '1'}
    records = []
    jobs = [(kind+'_'+name, argv) for kind in binaries for name, argv in commands(binaries[kind], adapters[kind])]
    for name in ('test_interval_investigation', 'test_interval_diagnosis'):
        jobs.append((name, [sys.executable, str(AUDIT/(name+'.py'))]))
    jobs.append(('cross_build_nested_cli', [sys.executable, str(AUDIT/'test_nested_cli.py'), '--bin', str(binaries['make']), '--compare-bin', str(binaries['cmake'])]))
    report = dict(platform=platform.platform(), python=sys.version, python_executable=sys.executable,
                  numpy=np.__version__, numpy_module=np.__file__, scipy=scipy.__version__,
                  binaries={kind: dict(path=str(path), sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                                      version=subprocess.check_output([str(path), '-ver'], text=True).strip()) for kind, path in binaries.items()},
                  scope='focused macOS release checks; not full coverage, external-data or whole-repository validation',
                  threads={key: env[key] for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')}, checks=records)
    sources = [REPO/'src/3dPLS.c', REPO/'src/thd_pls.c', REPO/'src/thd_pls.h']+sorted(AUDIT.glob('*.py'))
    report['source_sha256'] = {str(p.relative_to(REPO)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
    (out/'protocol.json').write_text(json.dumps({**report, 'commands': jobs}, indent=2)+'\n')
    for name, argv in jobs:
        log = out/(name+'.log'); start = time.monotonic()
        with log.open('w') as stream:
            try:
                proc = subprocess.run(argv, cwd=REPO, env=env, stdout=stream, stderr=subprocess.STDOUT)
                status, error = proc.returncode, None
            except OSError as exc:
                status, error = -1, str(exc)
        records.append(dict(name=name, command=argv, returncode=status, error=error,
                            elapsed_seconds=time.monotonic()-start, log=str(log)))
        print(('PASS' if status == 0 else 'FAIL'), name, flush=True)
        report['passed'] = all(r['returncode'] == 0 for r in records)
        report['complete'] = len(records) == len(jobs)
        (out/'report.json').write_text(json.dumps(report, indent=2)+'\n')
    if not report['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
