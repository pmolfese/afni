#!/usr/bin/env python3
"""Fresh frozen six-scenario nested-cone confirmation; failures stay failures.

This research prototype does not change production intervals or authorize M6.
Both coordinate (74) and whole-vector (12) gates are inherited unchanged.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
from itertools import permutations
import json
from pathlib import Path
import time

import numpy as np

import calibrate_bootstrap as original
from calibrate_cones import summarize
from nested_bootstrap import calibrate, index_plan
from test_bootstrap import align

PROTOCOL = dict(
    version='m5_nested_cone_v1', seed=2026120110, datasets=2000,
    outer_draws=499, inner_draws=199, level=.95,
    scenarios=original.PROTOCOL['scenarios'],
    method='Directed unit-U cone. Invert each inner type-7 squared-chord radius to cover its outer-parent error; take ceil(.95*B)-th required level; apply that level to outer type-7 squared-chord errors.',
    resampling='Within-group whole subjects; inner indices address outer positions, including duplicates; independent SeedSequence streams [bootstrap_seed, level, group].',
    degeneracy='Joint U/V matching to immediate parent at both levels. Relative rank 1e-10, gap 1e-6, match ambiguity 1e-8. Any failed or ambiguous requested fit invalidates affected final modes. No redraw, drop, rotation or fallback.',
    unresolved='Inner required levels above empirical support are infinity. If the selected outer coverage level is infinite, report undefined; never clip or extrapolate.',
    coordinate_family=74, region_family=12,
    gate='Each family separately uses one-sided 99% Clopper-Pearson lower bound on noncoverage, Bonferroni within family; flag lower > .05. Flag undefined rate >1%. Any computational failure fails the run.',
    coverage_estimand=original.PROTOCOL['estimand'],
    scope='Research confirmation for six regular Gaussian scenarios; no universal coverage or production validation claim. Separate verification seed 2026120109; confirmation never used for tuning.',
)


def evaluate(job):
    """All fits retained; truth used only after computing the calibrated region."""
    sid, did, outer, inner, seed = job
    sc = PROTOCOL['scenarios'][sid]
    record = dict(scenario=sc['name'], dataset=did)
    try:
        original.PROTOCOL['seed'] = seed
        x, y, groups, truth, resample_seed = original.matrices(sc, did, sid)
        z = np.column_stack([x, y]).astype(float).reshape(len(groups), sc['nc'], 5)
        blocks = [z[groups == g] for g in range(len(sc['sizes']))]
        first, second = index_plan(blocks, outer, inner, resample_seed)
        result = calibrate(blocks, sc['mode'], sc['norm'], first, second)
        fit = result['reference']
        k = int(fit['rank'])
        _, accounting_flags, _ = align(truth, fit)
        joint = (truth['u'][:, :2].T@fit['u'][:, :k]+truth['v'][:, :2].T@fit['v'][:, :k])/2
        chosen = max(permutations(range(k), 2), key=lambda a: sum(abs(joint[i, j]) for i, j in enumerate(a)))
        usable, covered, region_usable, region_covered = [], [], [], []
        for i, j in enumerate(chosen):
            sign = 1 if joint[i, j] >= 0 else -1
            lower, upper = result['bounds'][:, :, j]
            if sign < 0:
                lower, upper = -upper, -lower
            good = bool(result['valid'][j] and accounting_flags[i] == 0)
            usable.extend([int(good)]*len(lower))
            covered.extend((good & (lower <= truth['u'][:, i]) & (upper >= truth['u'][:, i])).astype(int).tolist())
            region_usable.append(int(good))
            region_covered.append(int(good and sign*truth['u'][:, i]@fit['u'][:, j] >= result['cutoff'][j]))
        finite_level = np.where(np.isfinite(result['level']), result['level'], np.nan)
        record.update(seed=resample_seed, usable=usable, covered=covered,
                      region_usable=region_usable, region_covered=region_covered,
                      observed_mode_for_truth=list(map(int, chosen)),
                      accounting_flags=accounting_flags.tolist(),
                      mode_flags=result['flags'].tolist(),
                      tail_unresolved=result['tail_unresolved'].astype(int).tolist(),
                      calibrated_level=[float(q) if np.isfinite(q) else None for q in finite_level],
                      outer_status_counts=result['outer_status_counts'].tolist(),
                      inner_status_counts=result['inner_status_counts'].tolist(),
                      outer_flagged_draws=(result['outer_flags'] != 0).sum(axis=0).tolist(),
                      inner_flagged_parent_counts=(result['inner_flags'] != 0).sum(axis=0).tolist(),
                      inner_valid_draws=result['inner_valid_counts'].sum(axis=0).tolist())
    except Exception as exc:
        record['failure'] = repr(exc)
    return record


def report_results(records, datasets):
    """Retain the exact old gates, and make missing/duplicate cases failures."""
    report = summarize(records, datasets)
    wanted = {(sc['name'], did) for sc in PROTOCOL['scenarios'] for did in range(datasets)}
    actual = [(r['scenario'], r['dataset']) for r in records]
    complete = len(actual) == len(set(actual)) and set(actual) == wanted
    report['complete'] = complete
    report['passed'] = report['passed'] and complete
    report['release_validated'] = False
    report['diagnostics'] = []
    for sc in PROTOCOL['scenarios']:
        cases = [r for r in records if r['scenario'] == sc['name'] and 'failure' not in r]
        if not cases:
            continue
        levels = [q for r in cases for q in r['calibrated_level'][:2] if q is not None]
        report['diagnostics'].append(dict(
            name=sc['name'], numerical_invalid_datasets=sum(any(r['mode_flags']) for r in cases),
            unresolved_tail_datasets=sum(any(r['tail_unresolved']) for r in cases),
            outer_status_counts=np.sum([r['outer_status_counts'] for r in cases], axis=0).tolist(),
            inner_status_counts=np.sum([r['inner_status_counts'] for r in cases], axis=0).tolist(),
            calibrated_level_range=[min(levels), max(levels)] if levels else None,
            calibrated_level_median=float(np.median(levels)) if levels else None))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--smoke', action='store_true')
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)
    datasets, outer, inner = (2, 19, 19) if args.smoke else (PROTOCOL['datasets'], PROTOCOL['outer_draws'], PROTOCOL['inner_draws'])
    seed = 2026120109 if args.smoke else PROTOCOL['seed']
    hashes = {name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
              for name in ('nested_bootstrap.py', 'calibrate_nested.py', 'calibrate_bootstrap.py', 'calibrate_cones.py', 'investigate_intervals.py', 'test_bootstrap.py', 'oracle.py')}
    protocol = dict(PROTOCOL, smoke=args.smoke, actual_datasets=datasets, actual_outer_draws=outer,
                    actual_inner_draws=inner, actual_seed=seed, source_sha256=hashes)
    # Written before any data generation or results, and never overwritten.
    (out/'protocol.json').write_text(json.dumps(protocol, indent=2)+'\n')
    jobs = [(sid, did, outer, inner, seed) for did in range(datasets) for sid in range(6)]
    records = []
    start = time.monotonic()
    with ProcessPoolExecutor(args.workers) as pool, (out/'datasets.jsonl').open('w') as stream:
        for record in pool.map(evaluate, jobs, chunksize=1):
            records.append(record)
            stream.write(json.dumps(record, allow_nan=False)+'\n')
            stream.flush()
            if len(records) % 60 == 0:
                print(len(records), '/', len(jobs), 'datasets;', round(time.monotonic()-start, 1), 'seconds', flush=True)
    report = report_results(records, datasets)
    report.update(protocol=protocol, elapsed_seconds=time.monotonic()-start,
                  total_outer_refits=len(records)*outer, total_inner_refits=len(records)*outer*inner)
    (out/'report.json').write_text(json.dumps(report, indent=2)+'\n')
    print('passed:', report['passed'], 'complete:', report['complete'], 'failures:', len(report['failures']))
    for name in ('coordinates', 'regions'):
        print(name, 'undercoverage:', sum(r['undercoverage_flags'] for r in report[name]),
              'undefined:', sum(r['undefined_flags'] for r in report[name]))
    if report['failures'] or (not args.smoke and not report['passed']):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
