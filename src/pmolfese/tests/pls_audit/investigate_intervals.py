#!/usr/bin/env python3
"""Exploratory interval comparison; never changes the production percentile API.

The existing Gaussian scenarios and coverage thresholds are retained. Candidate
selection uses this separate seed, not the later confirmatory calibration seed.
Every dataset is recorded, including rank/matching failures. NumPy batched SVD
is an independent prototype; production adoption requires a separate C oracle.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import permutations
import json
from pathlib import Path
import time

import numpy as np
from scipy.special import ndtr, ndtri
from scipy.stats import beta

import calibrate_bootstrap as original
from test_bootstrap import align


PROTOCOL = dict(
    version="m5_interval_investigation_v1", seed=2026120101,
    datasets=1000, draws=499, methods=["percentile", "basic", "bca"],
    scenarios=original.PROTOCOL["scenarios"],
    role="exploratory method comparison; not confirmatory calibration",
    degeneracy="all requested bootstrap fits must be valid per mode; BCa also requires all subject jackknife fits valid",
    bca="midrank bias fraction; stratified subject jackknife acceleration; type-7 endpoints; no clipping, fallback, redraw, or tail extrapolation",
    gate=original.PROTOCOL["gate"],
)


def cross_blocks(blocks, mode, norm):
    """Build equal-weight cell cross blocks from [batch,subject,condition,XY]."""
    result = []
    for block in blocks:
        x = block[..., :3]
        if mode == "task":
            means = x.mean(axis=1)
            result.append(means - means.mean(axis=1, keepdims=True))
        else:
            y = block[..., 3:]
            xc = x - x.mean(axis=1, keepdims=True)
            yc = y - y.mean(axis=1, keepdims=True)
            if norm == "correlation":
                xc = xc / x.std(axis=1, ddof=1, keepdims=True)
                yc = yc / y.std(axis=1, ddof=1, keepdims=True)
            r = np.einsum("bncq,bncp->bcqp", yc, xc) / (block.shape[1]-1)
            result.append(r.reshape(len(block), -1, 3))
    return np.concatenate(result, axis=1)


def matched(reference, cross, with_sources=False):
    """Batched exhaustive joint U/V assignment, with the production tolerances.

    This prototype uses at most three modes. A rank loss invalidates all modes;
    ties/ambiguous assignments invalidate affected modes, without rotation.
    """
    u, s, vt = np.linalg.svd(cross, full_matrices=False)
    v = vt.swapaxes(-1, -2)
    # Match the ordinary fit's V-pivot sign before even ambiguous comparisons.
    pivot = np.take_along_axis(v, np.abs(v).argmax(axis=1)[:, None, :], axis=1)[:, 0, :]
    orientation = np.where(pivot < 0, -1, 1)
    u *= orientation[:, None, :]
    v *= orientation[:, None, :]
    k = reference["rank"]
    ranks = (s > 1e-10*s[:, :1]).sum(axis=1)
    joint = (np.einsum("ui,buj->bij", reference["u"][:, :k], u)
             + np.einsum("vi,bvj->bij", reference["v"][:, :k], v))/2
    choices = np.array(list(permutations(range(s.shape[1]), k)))
    totals = np.stack([np.abs(joint[:, np.arange(k), a]).sum(axis=1)
                       for a in choices], axis=1)
    allowed = np.all(choices[None, :, :] < ranks[:, None, None], axis=-1)
    totals = np.where(allowed, totals, -np.inf)
    best = totals.argmax(axis=1)
    chosen = choices[best]
    good = np.broadcast_to((ranks >= k)[:, None], (len(s), k)).copy()
    for j in range(k):
        score = joint[np.arange(len(s)), j, chosen[:, j]]
        alternate = np.where(choices[None, :, j] != chosen[:, None, j], totals, -np.inf).max(axis=1)
        margin = np.zeros(len(s))
        best_total = totals[np.arange(len(s)), best]
        np.subtract(best_total, alternate, out=margin, where=np.isfinite(best_total))
        good[:, j] &= (np.abs(score) > 1e-8) & (margin > 1e-8)
        refgap = any(abs(reference["s"][j]-val) <= 1e-6*reference["s"][0]
                     for other, val in enumerate(reference["s"]) if other != j)
        good[:, j] &= not refgap
        drawgap = ((np.abs(s-s[np.arange(len(s)), chosen[:, j], None]) <= 1e-6*s[:, :1])
                   & (np.arange(s.shape[1])[None, :] != chosen[:, j, None])).any(axis=1)
        good[:, j] &= ~drawgap
    signs = np.where(joint[np.arange(len(s))[:, None], np.arange(k), chosen] < 0, -1, 1)
    values = np.take_along_axis(u, chosen[:, None, :], axis=2)*signs[:, None, :]
    return (values, good, chosen) if with_sources else (values, good)


def intervals(observed, samples, jackknife):
    """Compare ordinary percentiles, reflected quantiles, and stratified BCa.

    For group g, d_gi=(n_g-1)/n_g*(mean_jack_g-jack_gi). Acceleration is
    sum(d**3)/(6*sum(d**2)**1.5); scaling by group size is essential. See
    Efron (1987), doi:10.1080/01621459.1987.10478410, and SciPy 1.14.1
    scipy/stats/_resampling.py, _bca_interval's multi-sample formula.
    BCa endpoints outside the empirical order-statistic resolution are
    undefined, rather than silently replaced by the extreme sample values.
    """
    quantiles = np.quantile(samples, [.025, .975], axis=0, method="linear")
    result = dict(percentile=quantiles, basic=2*observed-quantiles[::-1])
    fraction = ((samples < observed).sum(axis=0)+(samples <= observed).sum(axis=0))/(2*len(samples))
    influences = np.concatenate([(len(jack)-1)/len(jack)*(jack.mean(axis=0)-jack)
                                 for jack in jackknife])
    with np.errstate(divide="ignore", invalid="ignore"):
        acceleration = np.sum(influences**3, axis=0)/(6*np.sum(influences**2, axis=0)**1.5)
        z0 = ndtri(fraction)
        z = z0+ndtri(np.array([.025, .975]))[:, None, None]
        denominator = 1-acceleration*z
        probabilities = ndtr(z0+z/denominator)
    good = (np.isfinite(acceleration) & np.isfinite(z0)
            & np.all(denominator > 0, axis=0)
            & (probabilities[0] >= 1/(len(samples)+1))
            & (probabilities[1] <= len(samples)/(len(samples)+1))
            & (probabilities[0] < probabilities[1]))
    bounds = np.full_like(quantiles, np.nan)
    for i, j in zip(*np.nonzero(good)):
        bounds[:, i, j] = np.quantile(samples[:, i, j], probabilities[:, i, j], method="linear")
    result["bca"] = bounds
    return result


def cone_intervals(observed, samples):
    """Directed 95% bootstrap spherical caps and exact coordinate projections.

    The cap is {u: ||u||=1, observed'u >= c}, with c the .05 quantile of
    aligned bootstrap cosines. This adapts the confidence-cone construction
    of Fisher et al. (2016), doi:10.1080/01621459.2015.1062383, to PLS unit-U
    vectors. Joint U/V sign alignment is retained (no absolute cosine or
    U-only sign changes). Its PLS coverage must be tested, not assumed.
    """
    # Equivalent unit-vector cosine; exact agreement stays at one despite
    # tiny floating-point errors in the stored factors' unit norms.
    cosine = 1-.5*np.sum((samples-observed)**2, axis=1)
    cutoff = np.quantile(np.clip(cosine, -1, 1), .05, axis=0, method="linear")
    return cutoff, project_cap(observed, cutoff)


def project_cap(observed, cutoff):
    """Coordinate extrema of a directed unit-sphere cap (no across-mode claim)."""
    a = np.clip(observed, -1, 1)
    radius = np.sqrt((1-a*a)*(1-cutoff*cutoff))
    low = np.where(-a >= cutoff, -1, a*cutoff-radius)
    high = np.where(a >= cutoff, 1, a*cutoff+radius)
    return np.array([low, high])


def evaluate(job):
    """Generate one dataset and record every candidate's coverage/invalidity."""
    sid, did, draws, candidate, seed_base = job
    sc = PROTOCOL["scenarios"][sid]
    record = dict(scenario=sc["name"], dataset=did)
    try:
        original.PROTOCOL["seed"] = seed_base
        x, y, groups, truth, seed = original.matrices(sc, did, sid)
        z = np.concatenate([x, y], axis=1).astype(float).reshape(len(groups), sc["nc"], 5)
        blocks = [z[groups == g] for g in range(len(sc["sizes"]))]
        cross = cross_blocks([b[None] for b in blocks], sc["mode"], sc["norm"])[0]
        ref = original.oracle.decompose(cross)
        rng = np.random.default_rng(seed)
        boot = [b[rng.integers(len(b), size=(draws, len(b)))] for b in blocks]
        samples, good = matched(ref, cross_blocks(boot, sc["mode"], sc["norm"]))
        valid_mode = good.all(axis=0)
        jackknife = []
        jackgood = valid_mode.copy()
        for g, block in enumerate(blocks):
            n = len(block)
            indices = np.array([np.delete(np.arange(n), i) for i in range(n)])
            jackblocks = [np.broadcast_to(b, (n,)+b.shape) for b in blocks]
            jackblocks[g] = block[indices]
            jack, valid = matched(ref, cross_blocks(jackblocks, sc["mode"], sc["norm"]))
            jackknife.append(jack)
            jackgood &= valid.all(axis=0)
        if candidate == "studentized_cone":
            from studentized_cones import angular_se
            ref_se = angular_se([b[None] for b in blocks], sc["mode"], sc["norm"])[0, :ref["rank"]]
            draw_se = angular_se(boot, sc["mode"], sc["norm"])
            _, _, sources = matched(ref, cross_blocks(boot, sc["mode"], sc["norm"]), with_sources=True)
            draw_se = np.take_along_axis(draw_se, sources, axis=1)
            valid_mode &= (np.isfinite(draw_se) & (draw_se > 0)).all(axis=0) & np.isfinite(ref_se) & (ref_se > 0)
            distance = np.linalg.norm(samples-ref["u"][:, :ref["rank"]], axis=1)
            with np.errstate(divide="ignore", invalid="ignore"):
                radius = np.quantile(distance/draw_se, .95, axis=0, method="linear")*ref_se
            cutoff = np.clip(1-.5*radius**2, -1, 1)
            bounds = dict(cone=project_cap(ref["u"][:, :ref["rank"]], cutoff))
        elif candidate == "cone":
            cutoff, limits = cone_intervals(ref["u"][:, :ref["rank"]], samples)
            bounds = dict(cone=limits)
        else:
            bounds = intervals(ref["u"][:, :ref["rank"]], samples, jackknife)
        _, flags, _ = align(truth, ref)
        joint = (truth["u"][:, :2].T@ref["u"][:, :ref["rank"]]
                 + truth["v"][:, :2].T@ref["v"][:, :ref["rank"]])/2
        chosen = max(permutations(range(ref["rank"]), 2),
                     key=lambda a: sum(abs(joint[i, j]) for i, j in enumerate(a)))
        if candidate in ("cone", "studentized_cone"):
            region_usable, region_covered = [], []
            for i, j in enumerate(chosen):
                sign = 1 if joint[i, j] >= 0 else -1
                valid = bool(valid_mode[j] and flags[i] == 0)
                region_usable.append(int(valid))
                region_covered.append(int(valid and sign*truth["u"][:, i]@ref["u"][:, j] >= cutoff[j]))
            record["cone_region"] = dict(usable=region_usable, covered=region_covered)
        for method, limits in bounds.items():
            usable, covered = [], []
            for i, j in enumerate(chosen):
                sign = 1 if joint[i, j] >= 0 else -1
                low, high = limits[:, :, j] if sign > 0 else -limits[::-1, :, j]
                valid = np.isfinite(low) & np.isfinite(high) & valid_mode[j] & (flags[i] == 0)
                if method == "bca":
                    valid &= jackgood[j]
                usable.extend(valid.astype(int))
                covered.extend((valid & (low <= truth["u"][:, i]) & (high >= truth["u"][:, i])).astype(int))
            record[method] = dict(usable=list(map(int, usable)), covered=list(map(int, covered)))
    except Exception as exc:
        record["failure"] = repr(exc)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True)
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--candidate", choices=("coordinate", "cone", "studentized_cone"), default="coordinate")
    parser.add_argument("--confirm-studentized", action="store_true",
                        help="frozen fresh-seed studentized confirmation; 2000 datasets/case; failures exit nonzero")
    args = parser.parse_args()
    if args.confirm_studentized and (args.candidate != "studentized_cone" or args.smoke):
        parser.error("--confirm-studentized requires --candidate studentized_cone without --smoke")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)
    datasets, draws = (3, 19) if args.smoke else (PROTOCOL["datasets"], PROTOCOL["draws"])
    protocol = dict(PROTOCOL, actual_datasets=datasets, actual_draws=draws, smoke=args.smoke)
    if args.candidate in ("cone", "studentized_cone"):
        protocol.update(version="m5_"+args.candidate+"_investigation_v1", methods=["cone", "cone_region"],
                        additional_gate="12 whole-vector regions tested separately with the same .01 familywise noncoverage criterion; coordinate family stays 74")
    if args.candidate == "studentized_cone":
        protocol["studentization"] = "radius = observed angular SE * type-7 .95 quantile of bootstrap chord length / bootstrap angular SE; SE is root trace of stratified subject-influence SVD differential covariance"
    if args.confirm_studentized:
        datasets = 2000
        protocol.update(version="m5_studentized_cone_confirmation_v1", seed=2026120105,
                        datasets=datasets, actual_datasets=datasets, role="fresh-seed confirmation; no candidate selection")
    (out/"protocol.json").write_text(json.dumps(protocol, indent=2)+"\n")
    start = time.monotonic()
    records = []
    with ProcessPoolExecutor(args.workers) as pool, (out/"datasets.jsonl").open("w") as stream:
        jobs = [(sid, did, draws, args.candidate, protocol["seed"]) for sid in range(len(PROTOCOL["scenarios"])) for did in range(datasets)]
        for record in pool.map(evaluate, jobs, chunksize=5):
            records.append(record)
            stream.write(json.dumps(record)+"\n")
            if len(records) % 100 == 0:
                stream.flush()
                print(len(records), "/", len(jobs), "datasets", flush=True)
    family = sum(2*len(sc["sizes"])*sc["nc"]*(2 if sc["mode"] == "behavior" else 1)
                 for sc in PROTOCOL["scenarios"])
    report = dict(protocol=protocol, family_per_method=family, failures=[r for r in records if "failure" in r], methods={})
    for method in protocol["methods"]:
        method_family = 12 if method == "cone_region" else family
        results = []
        for sc in PROTOCOL["scenarios"]:
            cases = [r[method] for r in records if r["scenario"] == sc["name"] and "failure" not in r]
            if not cases:
                continue
            usable = np.sum([r["usable"] for r in cases], axis=0)
            covered = np.sum([r["covered"] for r in cases], axis=0)
            missed = usable-covered
            lower = np.array([beta.ppf(.01/method_family, m, u-m+1) if m else 0 for m, u in zip(missed, usable)])
            coverage = np.divide(covered, usable, out=np.full(len(usable), np.nan), where=usable > 0)
            results.append(dict(name=sc["name"], usable=usable.tolist(), covered=covered.tolist(),
                                coverage=coverage.tolist(), undercoverage_flags=int(sum(lower > .05)),
                                undefined_flags=int(sum(usable < .99*datasets)),
                                noncoverage_lower99_bonferroni=lower.tolist()))
        report["methods"][method] = results
    report["elapsed_seconds"] = time.monotonic()-start
    report["passed"] = not report["failures"] and all(
        not r["undercoverage_flags"] and not r["undefined_flags"]
        for results in report["methods"].values() for r in results)
    (out/"report.json").write_text(json.dumps(report, indent=2)+"\n")
    for method, results in report["methods"].items():
        print(method, "undercoverage", sum(r["undercoverage_flags"] for r in results),
              "undefined", sum(r["undefined_flags"] for r in results), flush=True)
    if report["failures"]:
        raise SystemExit(f'{len(report["failures"])} computational failures')
    if args.confirm_studentized and not report["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
