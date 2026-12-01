#!/usr/bin/env python3
"""Frozen exploratory diagnostics, not a new interval or release calibration.

Compare draw count, subject count, and a Gaussian plug-in bootstrap without
changing the original coverage protocols. Retain complete subject profiles,
joint U/V matching, directed signs, and all-draw mode validity. Gaussian draws
are a diagnostic restricted to the single-cell Gaussian simulation, not a
proposed assumption for 3dPLS users. No production API is modified.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import time

import numpy as np
from scipy.stats import beta, wishart

import calibrate_bootstrap as original
import investigate_intervals as study


PROTOCOL = dict(
    version="m5_interval_diagnosis_v1", seed=2026120107, datasets=2000,
    draws=499, high_draws=4999, covariance_subject_counts=[128, 256, 512],
    role="exploratory diagnosis only; no candidate selection or release pass",
    degeneracy="joint U/V assignment and signs; all draws required per mode; no redraw, dropping, rotation, or fallback",
    gates="Original coordinate family 74 and separate vector family 12, each .01 Bonferroni; undefined >1%. Extra diagnostic arms do not replace the six release scenarios.",
    gaussian="Sample covariance from W_5(n-1, empirical covariance)/(n-1), centered at the observed fit; SciPy wishart.rvs. Single-group covariance only.",
    references=["https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.wishart.html"],
)


def arms():
    """Return fixed arms; high-draw and Gaussian arms reuse baseline datasets."""
    result = [dict(name=sc["name"], sid=i, scenario=dict(sc), draws=499,
                   resampling="subjects", original_scenario=True)
              for i, sc in enumerate(original.PROTOCOL["scenarios"])]
    covariance = original.PROTOCOL["scenarios"][1]
    for n in PROTOCOL["covariance_subject_counts"]:
        result.append(dict(name=f"covariance_n{n}", sid=1,
                           scenario=dict(covariance, sizes=[n]), draws=499,
                           resampling="subjects", original_scenario=False))
    for method, draws in (("subjects", PROTOCOL["high_draws"]), ("gaussian", 499)):
        result.append(dict(name=f"covariance_n64_{method}_{draws}", sid=1,
                           scenario=dict(covariance), draws=draws,
                           resampling=method, original_scenario=False))
    return result


def match_draws(reference, cross):
    """Match finite draws; any nonfinite draw invalidates every affected mode.

    Zero placeholders only permit batched SVD evaluation: they are rank-zero
    failures, never replacement observations and never included as valid draws.
    """
    finite = np.isfinite(cross).all(axis=(1, 2))
    safe = np.where(finite[:, None, None], cross, 0)
    values, good, sources = study.matched(reference, safe, with_sources=True)
    good &= finite[:, None]
    return values, good, sources


def coverage(reference, truth, cross, samples, good):
    """Summarize unchanged percentile/cap bounds in population mode order.

    Population matching is only for coverage accounting. Resampled modes were
    already aligned to the observed reference. Invalid modes are reported, not
    removed; population matching ambiguity also makes accounting undefined.
    """
    _, truth_good, sources = match_draws(truth, cross[None])
    selected = sources[0, :2]
    joint = (truth["u"][:, :2].T @ reference["u"]
             + truth["v"][:, :2].T @ reference["v"])/2
    signs = np.where(joint[np.arange(2), selected] < 0, -1, 1)
    center = reference["u"][:, selected]*signs
    draws = samples[:, :, selected]*signs
    valid = good[:, selected].all(axis=0) & truth_good[0, :2]
    percentile = np.quantile(draws, [.025, .975], axis=0, method="linear")
    cutoff, cone = study.cone_intervals(center, draws)
    target = truth["u"][:, :2]
    result = {}
    for name, bounds in (("percentile", percentile), ("cone", cone)):
        usable = np.broadcast_to(valid, target.shape) & np.isfinite(bounds).all(axis=0)
        result[name] = dict(
            usable=usable.T.ravel().astype(int).tolist(),
            covered=(usable & (bounds[0] <= target) & (target <= bounds[1])).T.ravel().astype(int).tolist(),
            below=(usable & (target < bounds[0])).T.ravel().astype(int).tolist(),
            above=(usable & (target > bounds[1])).T.ravel().astype(int).tolist())
    cosine = np.sum(center*target, axis=0)
    result["cone_region"] = dict(usable=valid.astype(int).tolist(),
                                 covered=(valid & (cosine >= cutoff)).astype(int).tolist())
    true_gap = truth["s"][0]**2-truth["s"][1]**2
    gap_ratio = float((reference["s"][0]**2-reference["s"][1]**2)/true_gap) if true_gap > 0 else None
    result.update(population_sources=selected.tolist(),
                  error_chord=np.linalg.norm(center-target, axis=0).tolist(),
                  radius_chord=np.sqrt(2*(1-cutoff)).tolist(),
                  valid_draws=good[:, selected].sum(axis=0).tolist(),
                  squared_gap_ratio=gap_ratio,
                  singular_values=reference["s"][:2].tolist(),
                  coordinate_error=(center-target).T.ravel().tolist(),
                  bootstrap_bias=(draws.mean(axis=0)-center).T.ravel().tolist(),
                  observed_radial_bias=np.sum(target*(center-target), axis=0).tolist(),
                  bootstrap_radial_bias=np.sum(center*(draws.mean(axis=0)-center), axis=0).tolist())
    return result


def evaluate(job):
    """Run one seeded diagnostic dataset, retaining computational failures."""
    arm, did, smoke = job
    record = dict(arm=arm["name"], dataset=did)
    try:
        original.PROTOCOL["seed"] = PROTOCOL["seed"]
        sc = arm["scenario"]
        x, y, groups, truth, seed = original.matrices(sc, did, arm["sid"])
        z = np.concatenate([x, y], axis=1).astype(float).reshape(len(groups), sc["nc"], 5)
        blocks = [z[groups == g] for g in range(len(sc["sizes"]))]
        cross = study.cross_blocks([b[None] for b in blocks], sc["mode"], sc["norm"])[0]
        reference = original.oracle.decompose(cross)
        draws = (39 if arm["draws"] > 499 else 19) if smoke else arm["draws"]
        rng = np.random.default_rng(seed)
        if arm["resampling"] == "subjects":
            sampled = [b[rng.integers(len(b), size=(draws, len(b)))] for b in blocks]
            with np.errstate(divide="ignore", invalid="ignore"):
                cross_draws = study.cross_blocks(sampled, sc["mode"], sc["norm"])
        else:
            assert sc["nc"] == 1 and len(blocks) == 1 and sc["norm"] == "covariance"
            n = len(z)
            # For Gaussian data the centered unbiased sample covariance has
            # n-1 degrees of freedom. Use the full XY covariance, not only R.
            empirical = np.cov(z[:, 0], rowvar=False, ddof=1)
            covariance_draws = wishart.rvs(df=n-1, scale=empirical/(n-1),
                                           size=draws, random_state=rng)
            cross_draws = covariance_draws[:, 3:, :3]
        samples, good, sources = match_draws(reference, cross_draws)
        record.update(coverage(reference, truth, cross, samples, good))
        record.update(seed=seed, draws=draws,
                      bootstrap_swap_fraction=(sources != np.arange(reference["rank"])).mean(axis=0).tolist())
    except Exception as exc:
        record["failure"] = repr(exc)
    return record


def summarize(records, datasets):
    """Use the unchanged gates; gap quartiles are descriptive, not selection."""
    result = dict(datasets=len(records), failures=[r for r in records if "failure" in r])
    valid = [r for r in records if "failure" not in r]
    if not valid:
        return result
    for method in ("percentile", "cone", "cone_region"):
        usable = np.sum([r[method]["usable"] for r in valid], axis=0)
        covered = np.sum([r[method]["covered"] for r in valid], axis=0)
        missed = usable-covered
        family = 12 if method == "cone_region" else 74
        lower = [float(beta.ppf(.01/family, m, u-m+1)) if m else 0.
                 for m, u in zip(missed, usable)]
        result[method] = dict(usable=usable.tolist(), covered=covered.tolist(),
            coverage=np.divide(covered, usable, out=np.full(len(usable), np.nan), where=usable>0).tolist(),
            undefined_rate=(1-usable/datasets).tolist(),
            undercoverage_flags=int(np.sum(np.array(lower)>.05)),
            undefined_flags=int(np.sum(usable<.99*datasets)),
            noncoverage_lower99_bonferroni=lower)
        if method != "cone_region":
            for tail in ("below", "above"):
                result[method][tail] = np.sum([r[method][tail] for r in valid], axis=0).tolist()
    # Bias summaries use only completely valid mode summaries, while every
    # dataset remains in coverage and undefined-rate counts above.
    complete = [r for r in valid if all(r["cone_region"]["usable"])]
    result["bias_diagnostic_datasets"] = len(complete)
    for field in ("coordinate_error", "bootstrap_bias", "observed_radial_bias", "bootstrap_radial_bias"):
        result["mean_"+field] = np.mean([r[field] for r in complete], axis=0).tolist() if complete else None
    result["mean_singular_values"] = np.mean([r["singular_values"] for r in valid], axis=0).tolist()
    result["population_swap_rate"] = np.mean([np.array(r["population_sources"]) != [0, 1] for r in valid], axis=0).tolist()
    result["mean_bootstrap_swap_fraction"] = np.mean([r["bootstrap_swap_fraction"] for r in valid], axis=0).tolist()
    result["gap_quartiles"] = []
    # A tied population has no positive reference gap. Keep those datasets
    # in all coverage/undefined counts, but do not form a gap-ratio diagnostic.
    valid = [r for r in valid if r["squared_gap_ratio"] is not None]
    gap = np.array([r["squared_gap_ratio"] for r in valid])
    result["gap_diagnostic_datasets"] = len(valid)
    result["mean_squared_gap_ratio"] = float(gap.mean()) if len(gap) else None
    for indices in np.array_split(np.argsort(gap, kind="stable"), 4):
        if not len(indices):
            continue
        group = [valid[i] for i in indices]
        usable = np.sum([r["cone_region"]["usable"] for r in group], axis=0)
        covered = np.sum([r["cone_region"]["covered"] for r in group], axis=0)
        result["gap_quartiles"].append(dict(datasets=len(group),
            gap_ratio_range=[float(gap[indices].min()), float(gap[indices].max())],
            coverage=np.divide(covered, usable, out=np.full(2, np.nan), where=usable>0).tolist(),
            mean_error=np.mean([r["error_chord"] for r in group], axis=0).tolist(),
            mean_radius=np.mean([r["radius_chord"] for r in group], axis=0).tolist()))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True)
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)
    datasets = 3 if args.smoke else PROTOCOL["datasets"]
    protocol = dict(PROTOCOL, arms=arms(), actual_datasets=datasets, smoke=args.smoke)
    (out/"protocol.json").write_text(json.dumps(protocol, indent=2)+"\n")
    records = []
    start = time.monotonic()
    jobs = [(a, d, args.smoke) for a in arms() for d in range(datasets)]
    with ProcessPoolExecutor(args.workers) as pool, (out/"datasets.jsonl").open("w") as stream:
        for record in pool.map(evaluate, jobs, chunksize=5):
            records.append(record)
            stream.write(json.dumps(record)+"\n")
            if len(records)%100 == 0:
                stream.flush()
                print(f"{len(records)}/{len(jobs)} datasets; {time.monotonic()-start:.1f}s", flush=True)
    report = dict(protocol=protocol, elapsed_seconds=time.monotonic()-start,
                  release_validated=False,
                  arms={a["name"]: summarize([r for r in records if r["arm"]==a["name"]], datasets) for a in arms()})
    report["original_family_passed"] = not any("failure" in r for r in records) and all(
        not report["arms"][a["name"]][method][flag]
        for a in arms() if a["original_scenario"]
        for method in ("percentile", "cone", "cone_region")
        for flag in ("undercoverage_flags", "undefined_flags"))
    (out/"report.json").write_text(json.dumps(report, indent=2)+"\n")
    for name, result in report["arms"].items():
        print(name, result.get("cone_region", {}), flush=True)
    if any("failure" in r for r in records):
        raise SystemExit("diagnostic computational failures; inspect report")
    if not args.smoke and not report["original_family_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
