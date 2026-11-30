"""Independent NumPy reference calculations for the 3dPLS M0 contract.

No AFNI code or external PLS implementation is called. Rows are observations,
columns are variables; cell ordering is first-seen group, then first-seen
condition. Returned arrays own their storage unless explicitly noted. This
module specifies deterministic fits, not calibrated resampling inference.
"""
import numpy as np

RANK_TOL = 1e-10


def matrix(values, name):
    """Copy a nonempty finite two-dimensional input, reporting bad coordinates."""
    a = np.array(values, dtype=np.float64, copy=True)
    if a.ndim != 2 or not all(a.shape):
        raise ValueError(f"{name}: expected nonempty rows x columns")
    bad = np.argwhere(~np.isfinite(a))
    if len(bad):
        row, col = bad[0]
        raise ValueError(f"{name}: nonfinite value at row {row + 1}, column {col + 1}")
    return a


def cells(subjects, groups, conditions):
    """Validate complete repeated designs and return named cells with row indices.

    Subject identifiers must be unique across groups. Every subject must have
    exactly one row per condition; cells require at least two subjects. Returned
    indices address the original input order, even when rows are interleaved.
    """
    if not subjects or not (len(subjects) == len(groups) == len(conditions)):
        raise ValueError("identity columns must have equal, nonzero length")
    for name, values in (("Subj", subjects), ("Group", groups), ("Condition", conditions)):
        if any(not isinstance(v, str) or not v.strip() for v in values):
            raise ValueError(f"{name}: identifiers must be nonempty strings")
    group_order = list(dict.fromkeys(groups))
    condition_order = list(dict.fromkeys(conditions))
    membership, rows = {}, {}
    for i, (s, g, c) in enumerate(zip(subjects, groups, conditions)):
        if s in membership and membership[s] != g:
            raise ValueError(f"subject {s}: inconsistent group at row {i + 1}")
        membership[s] = g
        if (s, c) in rows:
            raise ValueError(f"subject {s}: duplicate condition {c} at row {i + 1}")
        rows[s, c] = i
    for s in membership:
        for c in condition_order:
            if (s, c) not in rows:
                raise ValueError(f"subject {s}: missing condition {c}")
    result = []
    for g in group_order:
        selected = [s for s in membership if membership[s] == g]
        if len(selected) < 2:
            raise ValueError(f"group {g}: at least two independent subjects required")
        for c in condition_order:
            result.append((g, c, np.array([rows[s, c] for s in selected], dtype=int)))
    return result


def decompose(r, rank_tol=RANK_TOL):
    """Direct SVD, sorted values and joint signs determined by brain-side V.

    Returns all thin factors, retained rank and squared matrix-norm fractions.
    A zero matrix has rank zero and NaN fractions. Tied vectors are not unique.
    """
    r = matrix(r, "R")
    if not np.isfinite(rank_tol) or not 0 < rank_tol < 1:
        raise ValueError("rank tolerance must be in (0,1)")
    u, s, vt = np.linalg.svd(r, full_matrices=False)
    v = vt.T.copy()
    for j in range(len(s)):
        if v[np.argmax(np.abs(v[:, j])), j] < 0:
            u[:, j] *= -1
            v[:, j] *= -1
    # Normalize first to avoid overflow/underflow in the squared norm.
    fractions = (s / s[0])**2 if s[0] else np.full(len(s), np.nan)
    if s[0]:
        fractions /= fractions.sum()
    return dict(r=r, u=u, s=s, v=v, rank=int(np.count_nonzero(s > rank_tol*s[0])),
                fraction=fractions)


def behavior(x, y, subjects, groups, conditions, normalization="correlation"):
    """Fit equal-cell behavioral PLS; reject constant Y, exclude constant X.

    Cell transforms are learned from supplied rows only. Brain scores use the
    retained-feature V and Y scores the cell-specific U block. The validity
    mask indexes original X columns; returned V uses only retained columns.
    """
    x, y = matrix(x, "X"), matrix(y, "Y")
    layout = cells(subjects, groups, conditions)
    if x.shape[0] != y.shape[0] or x.shape[0] != len(subjects):
        raise ValueError("X/Y/identity row counts differ")
    if normalization not in ("correlation", "covariance"):
        raise ValueError("unknown normalization")
    valid = np.ones(x.shape[1], dtype=bool)
    for g, c, idx in layout:
        valid &= np.ptp(x[idx], axis=0) != 0
        if np.any(np.ptp(y[idx], axis=0) == 0):
            raise ValueError(f"Y: constant column in group {g}, condition {c}")
    if not valid.any():
        raise ValueError("X: no nonconstant features in all required cells")
    xz, yz = np.zeros((len(x), valid.sum())), np.zeros_like(y)
    transforms, blocks = [], []
    for g, c, idx in layout:
        xx, yy = x[idx][:, valid], y[idx]
        xm, ym = xx.mean(axis=0), yy.mean(axis=0)
        xs, ys = np.ones(xx.shape[1]), np.ones(yy.shape[1])
        if normalization == "correlation":
            xs, ys = xx.std(axis=0, ddof=1), yy.std(axis=0, ddof=1)
        xz[idx], yz[idx] = (xx-xm)/xs, (yy-ym)/ys
        blocks.append(yz[idx].T @ xz[idx] / (len(idx)-1))
        transforms.append(dict(group=g, condition=c, xmean=xm, ymean=ym, xscale=xs, yscale=ys))
    result = decompose(np.vstack(blocks))
    result.update(valid=valid, transforms=transforms, cells=layout,
                  x_scores=xz @ result["v"], y_scores=np.zeros((len(y), len(result["s"]))))
    q = y.shape[1]
    for block, (_, _, idx) in enumerate(layout):
        result["y_scores"][idx] = yz[idx] @ result["u"][block*q:(block+1)*q]
    return result


def task(x, subjects, groups, conditions):
    """SVD of equal-weight cell means centered across conditions within group.

    Brain scores subtract the fitted group's grand condition mean. U labels
    cells; there is no manufactured row-level Y score. Task data are not
    standardized across subjects and constant-within-cell features may carry
    real condition effects, so behavioral variance exclusions do not apply.
    """
    x = matrix(x, "X")
    layout = cells(subjects, groups, conditions)
    if len(set(conditions)) < 2:
        raise ValueError("task PLS requires at least two conditions")
    if x.shape[0] != len(subjects):
        raise ValueError("X/identity row counts differ")
    means = np.vstack([x[idx].mean(axis=0) for _, _, idx in layout])
    centered, row_centered = means.copy(), x.copy()
    for g in dict.fromkeys(groups):
        selected = [i for i, (gg, _, _) in enumerate(layout) if gg == g]
        grand = means[selected].mean(axis=0)
        centered[selected] -= grand
        for i in selected:
            row_centered[layout[i][2]] -= grand
    result = decompose(centered)
    result.update(means=means, cells=layout, x_scores=row_centered @ result["v"])
    return result


def contrasts(task_fit, coefficients):
    """Unit-L2 fixed contrasts over task cells; no rotation/orthogonalization.

    Each column must sum to zero within each group and columns must be linearly
    independent. Signed, unnormalized brain patterns are R' C; their norms are
    separate statistics. Overlapping contrasts are allowed, not made orthogonal.
    """
    c = matrix(coefficients, "contrasts")
    if c.shape[0] != len(task_fit["cells"]):
        raise ValueError("contrast rows must match named task cells")
    norms = np.linalg.norm(c, axis=0)
    if np.any(norms == 0):
        raise ValueError("zero contrast")
    c /= norms
    for g in dict.fromkeys(g for g, _, _ in task_fit["cells"]):
        selected = [i for i, (gg, _, _) in enumerate(task_fit["cells"]) if gg == g]
        if np.any(np.abs(c[selected].sum(axis=0)) > 1e-12):
            raise ValueError(f"contrast must sum to zero within group {g}")
    singular = np.linalg.svd(c, compute_uv=False)
    if c.shape[1] > len(singular) or np.any(singular <= RANK_TOL*singular[0]):
        raise ValueError("dependent contrasts")
    patterns = task_fit["r"].T @ c
    return dict(coefficients=c, pattern=patterns, norm=np.linalg.norm(patterns, axis=0))


def subject_rows(subjects, groups, conditions, assignments, bootstrap=False):
    """Expand explicit subject assignments to rows, preserving condition pairing.

    assignments maps each destination subject to a source subject in its group.
    Repeats require bootstrap=True. Returned indices follow original row order;
    bootstrap destinations are draw slots, not unique biological identities.
    """
    cells(subjects, groups, conditions)
    membership = dict(zip(subjects, groups))
    if set(assignments) != set(membership):
        raise ValueError("assignments must cover every subject exactly once")
    for dest, source in assignments.items():
        if source not in membership or membership[source] != membership[dest]:
            raise ValueError(f"invalid source subject for {dest}")
    if not bootstrap and len(set(assignments.values())) != len(assignments):
        raise ValueError("permutation repeats a source subject")
    lookup = {(s, c): i for i, (s, c) in enumerate(zip(subjects, conditions))}
    return np.array([lookup[assignments[s], c] for s, c in zip(subjects, conditions)])
