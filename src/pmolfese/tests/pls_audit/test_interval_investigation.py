#!/usr/bin/env python3
"""Independent checks of the exploratory vectorization and BCa equations."""
import numpy as np
from scipy.stats import bootstrap

import calibrate_bootstrap as original
import investigate_intervals as study
import oracle
from test_bootstrap import align
from studentized_cones import angular_se, cross_influences


def weighted_cross(blocks, mode, norm, group, subject, step):
    """Independent empirical-weight perturbation of one complete subject."""
    parts = []
    for g, block in enumerate(blocks):
        n = len(block)
        w = np.full(n, 1/n)
        if g == group:
            w *= 1-step
            w[subject] += step
        means = np.einsum('n,ncq->cq', w, block)
        if mode == 'task':
            part = means[:, :3]-means[:, :3].mean(axis=0)
        else:
            centered = block-means
            xy = np.einsum('n,ncq,ncp->cqp', w, centered[..., 3:], centered[..., :3])
            if norm == 'correlation':
                var = np.einsum('n,ncq->cq', w, centered**2)
                part = xy/np.sqrt(var[:, 3:, None]*var[:, None, :3])
            else:
                part = xy*n/(n-1)
            part = part.reshape(-1, 3)
        parts.append(part)
    return np.concatenate(parts)


def main():
    rng = np.random.default_rng(2026120102)
    for sc in original.PROTOCOL["scenarios"]:
        x, y, groups, _, _ = original.matrices(sc, 0, 0)
        ns, nc = len(groups), sc["nc"]
        ids = [list(map(str, a)) for a in (np.repeat(np.arange(ns), nc),
               np.repeat(groups, nc), np.tile(np.arange(nc), ns))]
        reference = (oracle.task(x, *ids) if sc["mode"] == "task" else
                     oracle.behavior(x, y, *ids, sc["norm"]))
        z = np.concatenate([x, y], axis=1).astype(float).reshape(ns, nc, 5)
        blocks = [z[groups == g] for g in range(len(sc["sizes"]))]
        cross = study.cross_blocks([b[None] for b in blocks], sc["mode"], sc["norm"])[0]
        np.testing.assert_allclose(cross, reference["r"], rtol=1e-12, atol=1e-14)
        influences = cross_influences([b[None] for b in blocks], sc['mode'], sc['norm'])[0]
        offset = 0
        for g, block in enumerate(blocks):
            step = 1e-5
            gradient = (weighted_cross(blocks, sc['mode'], sc['norm'], g, 0, step)
                        -weighted_cross(blocks, sc['mode'], sc['norm'], g, 0, -step))/(2*step)
            np.testing.assert_allclose(gradient, influences[offset]*np.sqrt(len(block)*(len(block)-1)), rtol=2e-6, atol=1e-9)
            offset += len(block)
        derivatives = []
        for influence in influences:
            step = 1e-5
            plus, _, _ = align(reference, oracle.decompose(cross+step*influence), 'u')
            minus, _, _ = align(reference, oracle.decompose(cross-step*influence), 'u')
            derivatives.append((plus-minus)/(2*step))
        finite_se = np.sqrt(np.sum(np.array(derivatives)**2, axis=(0, 1)))
        np.testing.assert_allclose(angular_se([b[None] for b in blocks], sc['mode'], sc['norm'])[0, :reference['rank']], finite_se, rtol=2e-6, atol=1e-9)
        draws = [b[rng.integers(len(b), size=(19, len(b)))] for b in blocks]
        cross = study.cross_blocks(draws, sc["mode"], sc["norm"])
        values, valid = study.matched(reference, cross)
        for i, r in enumerate(cross):
            expected, flags, _ = align(reference, oracle.decompose(r), "u")
            np.testing.assert_allclose(values[i], expected, rtol=1e-12, atol=1e-14)
            np.testing.assert_array_equal(valid[i], flags == 0)
    for cross in (np.eye(3), np.diag([1., .7, .2]), np.diag([1., 1.-1e-7, .2])):
        reference = oracle.decompose(cross)
        draws = np.array([cross, -cross, cross[:, ::-1]])
        values, valid = study.matched(reference, draws)
        for i, r in enumerate(draws):
            expected, flags, _ = align(reference, oracle.decompose(r), "u")
            np.testing.assert_allclose(values[i], expected, atol=1e-14)
            np.testing.assert_array_equal(valid[i], flags == 0)
        _, valid = study.matched(reference, np.array([np.diag([1., 0., 0.])]))
        assert not valid.any(), "rank loss must not become a valid interval"

    # Public SciPy BCa API: independent resampling and multi-sample jackknife.
    # Unequal group sizes detect the missing /n_g acceleration weighting bug.
    for sizes in ((25, 25), (21, 43)):
        a, b = (rng.exponential(size=n) for n in sizes)
        def statistic(a, b, axis=-1):
            return np.mean(a, axis=axis)-2*np.mean(b, axis=axis)
        result = bootstrap((a, b), statistic, vectorized=True, method="BCa",
                           n_resamples=1999, rng=np.random.default_rng(51))
        observed = np.array([[statistic(a, b)]])
        samples = result.bootstrap_distribution[:, None, None]
        jack = [np.array([statistic(np.delete(a, i), b) for i in range(len(a))])[:, None, None],
                np.array([statistic(a, np.delete(b, i)) for i in range(len(b))])[:, None, None]]
        actual = study.intervals(observed, samples, jack)["bca"][:, 0, 0]
        np.testing.assert_allclose(actual, result.confidence_interval, rtol=1e-12, atol=1e-14)
    constant = study.intervals(np.ones((1, 1)), np.ones((499, 1, 1)), [np.ones((8, 1, 1))])
    assert np.isnan(constant["bca"]).all()
    np.testing.assert_array_equal(constant["percentile"], 1)
    angle = .4
    center = np.array([[1.], [0.]])
    draws = np.array([[[np.cos(angle)], [s*np.sin(angle)]] for s in [-1, 1]*10])
    cutoff, bounds = study.cone_intervals(center, draws)
    np.testing.assert_allclose(cutoff, np.cos(angle), atol=1e-14)
    np.testing.assert_allclose(bounds[:, :, 0], [[np.cos(angle), -np.sin(angle)], [1, np.sin(angle)]], atol=1e-14)
    _, reflected = study.cone_intervals(-center, -draws)
    np.testing.assert_allclose(reflected, -bounds[::-1], atol=1e-14)
    # Independent grid on the unit circle checks cap extrema at non-axis centers.
    theta = np.linspace(-np.pi, np.pi, 1000001)
    circle = np.array([np.cos(theta), np.sin(theta)])
    for phi in (.2, 1.2, 2.7):
        center = np.array([[np.cos(phi)], [np.sin(phi)]])
        draws = np.array([[[np.cos(phi+s*angle)], [np.sin(phi+s*angle)]] for s in [-1, 1]*10])
        cutoff, bounds = study.cone_intervals(center, draws)
        inside = circle[:, (center.T@circle)[0] >= cutoff[0]]
        np.testing.assert_allclose(bounds[:, :, 0], [inside.min(axis=1), inside.max(axis=1)], atol=7e-6, rtol=0)
    print("PASS scalar SVD/matching, rank/tie policy, SciPy BCa, cap geometry, and finite-difference cluster/SVD derivatives")


if __name__ == "__main__":
    main()
