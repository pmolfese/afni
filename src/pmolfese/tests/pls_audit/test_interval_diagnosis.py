#!/usr/bin/env python3
"""Check diagnostic accounting against the prior oracle and explicit failures."""
import numpy as np
from scipy.stats import wishart

import diagnose_intervals as diagnosis
import investigate_intervals as study
import oracle
from test_bootstrap import align


def main():
    for arm in diagnosis.arms()[:6]:
        actual = diagnosis.evaluate((arm, 0, True))
        assert "failure" not in actual, actual
        expected = study.evaluate((arm["sid"], 0, 19, "cone", diagnosis.PROTOCOL["seed"]))
        assert "failure" not in expected, expected
        for method in ("cone", "cone_region"):
            for field in ("usable", "covered"):
                assert actual[method][field] == expected[method][field], (arm, method, field)

    for cross in (np.array([[1., 0., 0.], [0., .5, 0.]]),
                  np.diag([1., .5, .5]), np.eye(3)):
        reference = oracle.decompose(cross)
        draws = np.array([cross, -cross, cross[:, ::-1], np.zeros_like(cross)])
        values, good, sources = diagnosis.match_draws(reference, draws)
        for i in range(len(draws)):
            fit = oracle.decompose(draws[i])
            if fit["rank"] < reference["rank"]:
                assert not good[i].any(), "rank loss must invalidate every mode"
                continue
            expected, flags, _ = align(reference, fit, "u")
            np.testing.assert_array_equal(good[i], flags == 0)
            if good[i].any():
                np.testing.assert_allclose(values[i][:, good[i]], expected[:, good[i]], atol=1e-14)
        report = diagnosis.coverage(reference, reference, cross, values, good)
        assert not any(report["cone_region"]["usable"]), "rank-zero draw was dropped"

    cross = np.array([[1., 0., 0.], [0., .5, 0.]])
    reference = oracle.decompose(cross)
    draws = np.repeat(cross[None], 19, axis=0)
    values, good, _ = diagnosis.match_draws(reference, draws)
    report = diagnosis.coverage(reference, reference, cross, values, good)
    assert report["cone_region"] == dict(usable=[1, 1], covered=[1, 1])
    np.testing.assert_array_equal(report["radius_chord"], 0)
    draws[-1, 0, 0] = np.nan
    values, good, _ = diagnosis.match_draws(reference, draws)
    assert good[:-1].all() and not good[-1].any()
    report = diagnosis.coverage(reference, reference, cross, values, good)
    assert report["valid_draws"] == [18, 18]
    assert report["cone_region"]["usable"] == [0, 0]
    for method in ("percentile", "cone"):
        assert not any(report[method]["usable"])

    # Larger B must extend the same within-group draws for this single-group
    # control, rather than changing its data or initial bootstrap indices.
    rng1, rng2 = np.random.default_rng(73), np.random.default_rng(73)
    np.testing.assert_array_equal(rng1.integers(64, size=(499, 64)),
                                  rng2.integers(64, size=(4999, 64))[:499])
    base, high = diagnosis.arms()[1], diagnosis.arms()[-2]
    assert base["sid"] == high["sid"] and base["scenario"] == high["scenario"]
    assert diagnosis.summarize([{"failure": "sentinel"}], 1)["failures"]
    # Independently check the Gaussian arm's n-1 scaling. Each element of an
    # unbiased Gaussian covariance has variance (C_ii*C_jj+C_ij**2)/(n-1).
    # Six Monte Carlo standard errors bound all 25 means without using PLS.
    covariance = np.eye(5)
    covariance[0, 3] = covariance[3, 0] = .4
    count, n = 30000, 64
    draws = wishart.rvs(df=n-1, scale=covariance/(n-1), size=count,
                        random_state=np.random.default_rng(2026120108))
    mean_se = np.sqrt((np.outer(np.diag(covariance), np.diag(covariance))
                       + covariance**2)/((n-1)*count))
    assert np.all(np.abs(draws.mean(axis=0)-covariance) < 6*mean_se)
    print("PASS previous coverage oracle, scalar matching, rank/ties/nonfinite draws, constant directions, paired draw counts, and Gaussian covariance scaling")


if __name__ == "__main__":
    main()
