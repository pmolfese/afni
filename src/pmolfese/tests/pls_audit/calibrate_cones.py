#!/usr/bin/env python3
"""Frozen, fresh-seed coverage test of production U-cone bounds and regions.

No candidate selection, parameter tuning, redraw, or partial-draw intervals.
The old 74-coordinate gate is unchanged; a separate 12-region gate additionally
tests the stronger whole-vector claim. Non-smoke failures return nonzero.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import permutations
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np
from scipy.stats import beta
import calibrate_bootstrap as original
from test_bootstrap import align


PROTOCOL = dict(
    version="m5_cone_gaussian_v1", seed=2026120103, datasets=2000, draws=499,
    level=.95, scenarios=original.PROTOCOL["scenarios"],
    method="directed unit-U cone; .05 type-7 cosine cutoff; exact coordinate projection",
    degeneracy="unchanged production all-draw flags/counts; no redraw or fallback",
    coverage_estimand=original.PROTOCOL["estimand"],
    coordinate_family=74, region_family=12,
    gate="Each family separately uses the existing one-sided 99% Clopper-Pearson lower bound on noncoverage, Bonferroni within family; flag lower > .05. Flag undefined rate >1%. Any computational failure fails the run.",
    scope="six regular Gaussian designs only; no universal, across-mode, or BSR significance claim",
)


def evaluate(job):
    """Use the production adapter, accounting against independent population SVD."""
    binary, sid, did, draws = job
    sc = PROTOCOL["scenarios"][sid]
    record = dict(scenario=sc["name"], dataset=did)
    try:
        original.PROTOCOL["seed"] = PROTOCOL["seed"]
        x, y, groups, truth, seed = original.matrices(sc, did, sid)
        nc, ns = sc["nc"], len(groups)
        header = [int(sc["mode"] == "task"), int(sc["norm"] == "covariance"),
                  len(x), ns, len(sc["sizes"]), nc, 3, 2, draws, seed, 1]
        identities = zip(np.repeat(np.arange(ns), nc), np.repeat(groups, nc), np.tile(np.arange(nc), ns))
        text = " ".join(map(str, header))+"\n"
        text += "\n".join(" ".join(map(str, row)) for row in identities)+"\n"
        text += " ".join(map(str, x.ravel()))+"\n"
        if sc["mode"] == "behavior":
            text += " ".join(map(str, y.ravel()))+"\n"
        result = subprocess.run([binary], input=text, text=True, capture_output=True,
            env={**os.environ, "PLS_AUDIT_SUMMARY":"1", "PLS_AUDIT_COVERAGE":"1",
                 "PLS_AUDIT_INTERVAL":"cone", "OMP_NUM_THREADS":"1"})
        if result.returncode:
            raise RuntimeError(result.stderr)
        rows = [np.fromstring(row, sep=" ") for row in result.stdout.splitlines()]
        assert len(rows) == 10
        k, r, nu, p = rows[0].astype(int)
        fit = dict(rank=k, s=rows[1], u=rows[2].reshape(nu, r), v=rows[3].reshape(p, r))
        low, high = rows[4].reshape(nu, k), rows[5].reshape(nu, k)
        valid, cutoff = rows[6].reshape(nu, k).astype(bool), rows[9]
        _, flags, _ = align(truth, fit)
        joint = (truth["u"][:, :2].T@fit["u"][:, :k]+truth["v"][:, :2].T@fit["v"][:, :k])/2
        chosen = max(permutations(range(k), 2), key=lambda a: sum(abs(joint[i, j]) for i, j in enumerate(a)))
        covered, usable, region_covered, region_usable = [], [], [], []
        for i, j in enumerate(chosen):
            sign = 1 if joint[i, j] >= 0 else -1
            lower, upper = (low[:, j], high[:, j]) if sign > 0 else (-high[:, j], -low[:, j])
            good = valid[:, j] & (flags[i] == 0)
            usable.extend(good.astype(int))
            covered.extend((good & (lower <= truth["u"][:, i]) & (upper >= truth["u"][:, i])).astype(int))
            region_good = bool(good.all() and np.isfinite(cutoff[j]))
            region_usable.append(int(region_good))
            region_covered.append(int(region_good and sign*truth["u"][:, i]@fit["u"][:, j] >= cutoff[j]))
        record.update(seed=seed, usable=list(map(int, usable)), covered=list(map(int, covered)),
                      region_usable=region_usable, region_covered=region_covered,
                      refit_counts=rows[8].astype(int).tolist())
    except Exception as exc:
        record["failure"] = repr(exc)
    return record


def summarize(records, datasets):
    """Keep the predeclared coordinate and whole-vector rejection gates separate."""
    report = dict(failures=[r for r in records if "failure" in r], coordinates=[], regions=[])
    for name, prefix, family in [("coordinates", "", 74), ("regions", "region_", 12)]:
        for sc in PROTOCOL["scenarios"]:
            cases = [r for r in records if r["scenario"] == sc["name"] and "failure" not in r]
            if not cases:
                continue
            usable = np.sum([r[prefix+"usable"] for r in cases], axis=0)
            covered = np.sum([r[prefix+"covered"] for r in cases], axis=0)
            missed = usable-covered
            lower = np.array([beta.ppf(.01/family, m, u-m+1) if m else 0 for m, u in zip(missed, usable)])
            report[name].append(dict(name=sc["name"], usable=usable.tolist(), covered=covered.tolist(),
                conditional_coverage=np.divide(covered, usable, out=np.full(len(usable), np.nan), where=usable > 0).tolist(),
                undefined_rate=(1-usable/datasets).tolist(), noncoverage_lower99_bonferroni=lower.tolist(),
                undercoverage_flags=int(sum(lower > .05)), undefined_flags=int(sum(usable < .99*datasets))))
    report["passed"] = not report["failures"] and all(
        not row["undercoverage_flags"] and not row["undefined_flags"]
        for kind in ("coordinates", "regions") for row in report[kind])
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)
    datasets, draws = (3, 19) if args.smoke else (PROTOCOL["datasets"], PROTOCOL["draws"])
    protocol = dict(PROTOCOL, smoke=args.smoke, actual_datasets=datasets, actual_draws=draws)
    (out/"protocol.json").write_text(json.dumps(protocol, indent=2)+"\n")
    binary = str(Path(args.bin).resolve(strict=True))
    jobs = [(binary, sid, did, draws) for sid in range(len(PROTOCOL["scenarios"])) for did in range(datasets)]
    start = time.monotonic()
    records = []
    with ProcessPoolExecutor(args.workers) as pool, (out/"datasets.jsonl").open("w") as stream:
        for record in pool.map(evaluate, jobs, chunksize=5):
            records.append(record)
            stream.write(json.dumps(record)+"\n")
            if len(records) % 200 == 0:
                stream.flush()
                print(len(records), "/", len(jobs), "datasets", flush=True)
    report = summarize(records, datasets)
    report.update(protocol=protocol, elapsed_seconds=time.monotonic()-start)
    (out/"report.json").write_text(json.dumps(report, indent=2)+"\n")
    print("passed:", report["passed"], "computational failures:", len(report["failures"]))
    for name in ("coordinates", "regions"):
        print(name, "undercoverage:", sum(r["undercoverage_flags"] for r in report[name]),
              "undefined:", sum(r["undefined_flags"] for r in report[name]))
    if report["failures"] or (not args.smoke and not report["passed"]):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
