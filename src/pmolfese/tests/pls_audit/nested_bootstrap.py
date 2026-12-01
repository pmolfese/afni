"""Research-only nested calibration of directed PLS unit-U confidence cones.

Outer fits align jointly in U/V to the observed fit; inner fits align jointly
to their own outer parent. All subjects retain their condition profiles and
groups at both levels. Numerical tolerances and failure flags match production.
This small-matrix prototype supports at most three thin modes, not voxel maps.

For outer squared chord e_b and inner squared chords e_bi, let t_b be the
smallest type-7 quantile level whose inner radius includes e_b. Take the
ceil(.95*B)-th ordered t_b, then use that level in the original outer errors.
This inverts the empirical inner-region coverage curve, rather than adding a
fixed confidence-level adjustment. An unattainable level is infinity, not 1.
See DiCiccio, Martin & Young (1992), Statistics and Computing 2:161-171,
https://www.math.wustl.edu/~kuffner/AlastairYoung/DiCiccioMartinYoung1992a.pdf
for iterated bootstrap coverage calibration. Its scalar argument motivates
this region experiment; it does not establish coverage for PLS directions.
"""
from itertools import permutations
import math

import numpy as np

from investigate_intervals import cross_blocks, project_cap


def fit_batch(blocks, mode, norm):
    """Fit [batch,subject,condition,XY] blocks with fixed retained X columns.

    Nonfinite input is a hard error. Behavioral constant X/Y statuses follow
    production cell order, before SVD; task means may be constant within cells.
    Original observations must already have all three X features retained.
    Invalid matrices are only replaced by rank-zero SVD placeholders; they
    retain failure status and cannot contribute to any valid interval.
    """
    if any(not np.isfinite(b).all() for b in blocks):
        raise ValueError("nonfinite nested bootstrap input")
    status = np.zeros(len(blocks[0]), dtype=int)
    if mode == "behavior":
        for block in blocks:
            constant = np.ptp(block, axis=1) == 0
            for c in range(block.shape[2]):
                status[(status == 0) & constant[:, c, :3].any(axis=1)] = 1
                status[(status == 0) & constant[:, c, 3:].any(axis=1)] = 2
    with np.errstate(divide="ignore", invalid="ignore"):
        cross = cross_blocks(blocks, mode, norm)
    cross = np.where((status == 0)[:, None, None], cross, 0.)
    if not np.isfinite(cross).all():
        raise ValueError("nonfinite nested cross matrix")
    u, s, vt = np.linalg.svd(cross, full_matrices=False)
    if s.shape[1] > 3:
        raise ValueError("research prototype supports at most three modes")
    v = vt.swapaxes(-1, -2)
    pivot = np.take_along_axis(v, np.abs(v).argmax(axis=1)[:, None], axis=1)[:, 0]
    sign = np.where(pivot < 0, -1, 1)
    return dict(cross=cross, u=u*sign[:, None], s=s, v=v*sign[:, None],
                rank=(s > 1e-10*s[:, :1]).sum(axis=1), status=status)


def match_pairs(reference, draw):
    """Exhaustively match paired batches, supporting different parent ranks.

    Return aligned U, source columns, per-mode flags, and per-fit statuses.
    Flags: reference tie=1, draw tie=2, ambiguous joint match=4, refit failure=8.
    Rank loss invalidates all retained parent modes, even a seemingly stable
    leading one. Inactive columns remain NaN/-1 and are never summarized.
    """
    n, rows, r = reference["u"].shape
    values = np.full((n, rows, r), np.nan)
    source = np.full((n, r), -1, dtype=int)
    flags = np.zeros((n, r), dtype=int)
    status = draw["status"].copy()
    status[(status == 0) & (draw["rank"] < reference["rank"])] = 3
    for k in range(1, r+1):
        ix = np.flatnonzero(reference["rank"] == k)
        if not len(ix):
            continue
        ru, rv = reference["u"][ix, :, :k], reference["v"][ix, :, :k]
        du, dv = draw["u"][ix], draw["v"][ix]
        joint = (np.einsum("bui,buj->bij", ru, du)+np.einsum("bvi,bvj->bij", rv, dv))/2
        choices = np.array(list(permutations(range(r), k)))
        totals = np.stack([np.abs(joint[:, np.arange(k), c]).sum(axis=1) for c in choices], axis=1)
        allowed = np.all(choices[None] < draw["rank"][ix, None, None], axis=2)
        totals = np.where(allowed, totals, -np.inf)
        best = totals.argmax(axis=1)
        chosen = choices[best]
        selected = joint[np.arange(len(ix))[:, None], np.arange(k), chosen]
        block_flags = np.zeros((len(ix), k), dtype=int)
        for j in range(k):
            alternatives = np.where(choices[None, :, j] != chosen[:, None, j], totals, -np.inf).max(axis=1)
            top = totals[np.arange(len(ix)), best]
            margin = np.zeros(len(ix))
            np.subtract(top, alternatives, out=margin, where=np.isfinite(top))
            block_flags[(np.abs(selected[:, j]) <= 1e-8) | (margin <= 1e-8), j] |= 4
            rs, ds = reference["s"][ix], draw["s"][ix]
            ref_tie = ((np.abs(rs-rs[:, j, None]) <= 1e-6*rs[:, :1])
                       & (np.arange(r)[None] != j)).any(axis=1)
            draw_tie = ((np.abs(ds-ds[np.arange(len(ix)), chosen[:, j], None]) <= 1e-6*ds[:, :1])
                        & (np.arange(r)[None] != chosen[:, j, None])).any(axis=1)
            block_flags[ref_tie, j] |= 1
            block_flags[draw_tie, j] |= 2
        failed = (status[ix] != 0) | (reference["status"][ix] != 0)
        block_flags[failed] = 8
        values[ix, :, :k] = np.take_along_axis(du, chosen[:, None], axis=2)*np.where(selected < 0, -1, 1)[:, None]
        source[ix, :k] = chosen
        flags[ix, :k] = block_flags
    flags[reference["rank"] == 0] = 8
    return values, source, flags, status


def required_levels(inner_errors, outer_errors):
    """Invert type-7 inner radii exactly; arrays are [outer,inner,mode].

    Equality at a tied order statistic uses its first occurrence. A target
    above the largest inner error is unattainable and returns infinity. Zero
    error with all-zero draws has level zero and retains a zero-width region.
    """
    count = inner_errors.shape[1]
    if count < 2:
        raise ValueError("at least two inner draws required")
    finite = np.isfinite(inner_errors).all(axis=1) & np.isfinite(outer_errors)
    ordered = np.sort(np.where(finite[:, None], inner_errors, 0.), axis=1)
    outer_errors = np.where(finite, outer_errors, 0.)
    index = (ordered < outer_errors[:, None]).sum(axis=1)
    right = np.take_along_axis(ordered, np.minimum(index, count-1)[:, None], axis=1)[:, 0]
    left = np.take_along_axis(ordered, np.maximum(index-1, 0)[:, None], axis=1)[:, 0]
    fraction = np.divide(outer_errors-left, right-left, out=np.zeros_like(outer_errors), where=right>left)
    level = (index-1+fraction)/(count-1)
    return np.where(finite, np.where(index == 0, 0., np.where(index == count, np.inf, level)), np.inf)


def finalize(outer_errors, levels, flags, center):
    """Invert the outer coverage step function without dropping invalid fits."""
    count, k = outer_errors.shape
    chosen = np.sort(levels, axis=0)[math.ceil(.95*count)-1]
    valid = (flags == 0) & np.isfinite(chosen)
    cutoff = np.full(k, np.nan)
    for j in np.flatnonzero(valid):
        radius2 = np.quantile(outer_errors[:, j], chosen[j], method="linear")
        cutoff[j] = 1-.5*radius2
    return dict(level=chosen, valid=valid, cutoff=cutoff,
                bounds=project_cap(center, cutoff), flags=flags,
                tail_unresolved=~np.isfinite(chosen))


def index_plan(blocks, outer, inner, seed):
    """Independent group streams of whole-subject indices at both levels.

    Inner indices refer to positions in each outer sample (including duplicate
    positions), not directly to original subjects. Group sizes are preserved.
    Plans are independent of evaluation batch size and worker scheduling.
    """
    if outer < 2 or inner < 2:
        raise ValueError("at least two draws per level required")
    first, second = [], []
    for g, block in enumerate(blocks):
        n = len(block)
        first.append(np.random.default_rng(np.random.SeedSequence([seed, 0, g])).integers(n, size=(outer, n), dtype=np.int32))
        second.append(np.random.default_rng(np.random.SeedSequence([seed, 1, g])).integers(n, size=(outer, inner, n), dtype=np.int32))
    return first, second


def calibrate(blocks, mode, norm, first, second, batch=8):
    """Compute research nested cones from explicit two-level subject plans.

    Full outer/inner refits are evaluated, even when one has already made a
    mode invalid. Store only scalar errors/levels and validity diagnostics.
    Each inner fit uses its parent's full retained rank, including nuisance
    modes beyond the two population modes assessed in calibration studies.
    """
    outer, inner = second[0].shape[:2]
    if batch < 1 or outer < 2 or inner < 2 or len(blocks) != len(first) or len(blocks) != len(second):
        raise ValueError("invalid nested resampling dimensions")
    for b, a, c in zip(blocks, first, second):
        n = len(b)
        if a.shape != (outer, n) or c.shape != (outer, inner, n) or np.any(a<0) or np.any(a>=n) or np.any(c<0) or np.any(c>=n):
            raise ValueError("nested subject index outside its group")
    observed = fit_batch([b[None] for b in blocks], mode, norm)
    k = int(observed["rank"][0])
    if k == 0 or observed["status"][0]:
        raise ValueError("observed fit must retain all input X columns and positive rank")
    outer_blocks = [b[a] for b, a in zip(blocks, first)]
    outer_fit = fit_batch(outer_blocks, mode, norm)
    ref = {key: np.repeat(value, outer, axis=0) for key, value in observed.items()}
    values, sources, outer_flags, outer_status = match_pairs(ref, outer_fit)
    errors = np.clip(np.sum((values[:, :, :k]-observed["u"][0, :, :k])**2, axis=1), 0, 4)
    levels = np.full((outer, k), np.inf)
    inner_flags = np.zeros((outer, k), dtype=int)
    inner_counts = np.zeros(4, dtype=int)
    inner_valid_counts = np.zeros((outer, k), dtype=int)
    for start in range(0, outer, batch):
        end = min(start+batch, outer)
        size = end-start
        inner_blocks = [b[start:end][np.arange(size)[:, None, None], indices[start:end]].reshape(size*inner, *b.shape[1:])
                        for b, indices in zip(outer_blocks, second)]
        fits = fit_batch(inner_blocks, mode, norm)
        parents = {key: np.repeat(value[start:end], inner, axis=0) for key, value in outer_fit.items()}
        aligned, _, flags, statuses = match_pairs(parents, fits)
        inner_counts += np.bincount(statuses, minlength=4)
        distances = np.clip(np.sum((aligned-parents["u"])**2, axis=1), 0, 4).reshape(size, inner, -1)
        flags = flags.reshape(size, inner, -1)
        # Squared distances are invariant to the common joint sign relating
        # each raw outer mode to its observed-mode label; only reorder them.
        selected = sources[start:end, None, :k]
        distances = np.take_along_axis(distances, selected, axis=2)
        flags = np.take_along_axis(flags, selected, axis=2)
        inner_flags[start:end] = np.bitwise_or.reduce(flags, axis=1)
        inner_valid_counts[start:end] = (flags == 0).sum(axis=1)
        # Invalid distances cannot produce a usable interval; infinity keeps
        # their calibration levels explicitly unresolved until flags finalize.
        distances = np.where(np.isfinite(distances), distances, np.inf)
        levels[start:end] = required_levels(distances, errors[start:end])
    combined = np.bitwise_or.reduce(outer_flags[:, :k] | inner_flags, axis=0)
    result = finalize(errors, levels, combined, observed["u"][0, :, :k])
    result.update(reference={key: value[0] for key, value in observed.items()},
                  outer_errors=errors, outer_levels=levels,
                  outer_flags=outer_flags[:, :k], inner_flags=inner_flags,
                  inner_valid_counts=inner_valid_counts,
                  outer_status_counts=np.bincount(outer_status, minlength=4),
                  inner_status_counts=inner_counts)
    return result
