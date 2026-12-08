"""M9a executable specification, not production CCA or a command-line feature.

C2 supplies its frozen preprocessing/projection and grouped identity rules.
Two independent ridge solves operate on that same training-only residual state:
feature-covariance whitening and row-Gram eigen factors. No regression surrogate.
"""
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
from types import MappingProxyType

import numpy as np
from scipy.linalg import eigh, svd
import cca_heldout_reference as c2

PROTOCOL_PATH = Path(__file__).with_name('cca_ridge_protocol.json')
PROTOCOL_SHA256 = '9aa0e47a33dbd4f2e15f4f33b88a1c9a9b2cd6a9589a3f61e9766f91fb35c9c3'
if hashlib.sha256(PROTOCOL_PATH.read_bytes()).hexdigest() != PROTOCOL_SHA256:
    raise RuntimeError('M9a reference protocol changed')
PROTOCOL = json.loads(PROTOCOL_PATH.read_text())
TOL, GAP = PROTOCOL['rank_tol'], PROTOCOL['gap_tol']
TIE = PROTOCOL['selection_tie_atol']
FAILED = 32


def penalty(value):
    if isinstance(value, (bool, str)) or np.ndim(value) != 0:
        raise ValueError('penalty must be a finite nonnegative scalar')
    value = float(value)
    if not np.isfinite(value) or value < 0:
        raise ValueError('penalty must be a finite nonnegative scalar')
    return value


def residual(model, value, block, z=None):
    """Apply C2 training transforms without a CCA projection or refit."""
    value = c2.matrix(value); s = model.state
    if value.shape[1] != s['p' if block == 'x' else 'q']:
        raise ValueError('feature schema dimensions differ')
    result = value-s[block+'_mean']-c2.new_design(model, z, len(value))@s[block+'_beta']
    result[:, s[block+'_excluded']] = 0
    return result


def _primal(x, y, df, lx, ly):
    """Dense feature-covariance inverse square roots on retained supports."""
    sx, sy, cross = x.T@x/df, y.T@y/df, x.T@y/df
    whiten = []
    for covariance, lam in ((sx, lx), (sy, ly)):
        values, vectors = eigh(covariance+lam*np.eye(len(covariance)))
        if np.any(values <= 0) or not np.isfinite(values).all():
            raise ValueError('nonpositive or unrepresentable retained covariance')
        whiten.append((vectors/np.sqrt(values))@vectors.T)
    left, roots, right = svd(whiten[0]@cross@whiten[1], full_matrices=False)
    return roots, whiten[0]@left, whiten[1]@right.T


def _dual(x, y, df, lx, ly):
    """Row-Gram solves; known retained ranks avoid estimating null rank by squaring tolerance.

    This reference uses n-by-n eigensystems, not feature covariance matrices.
    Very ill-conditioned supports may lose precision in Gram construction;
    production should use a stable thin SVD and be checked against both oracles.
    """
    factors = []
    for value, lam in ((x, lx), (y, ly)):
        values, vectors = eigh(value@value.T)
        rank = value.shape[1]
        values, u = values[-rank:][::-1], vectors[:, -rank:][:, ::-1]
        if np.any(values <= 0) or not np.isfinite(values).all():
            raise ValueError('row-Gram cannot resolve retained support')
        singular = np.sqrt(values)
        v = value.T@u/singular
        denom = np.sqrt(values+df*lam)
        factors.append((u*(singular/denom), v*(np.sqrt(df)/denom)))
    left, roots, right = svd(factors[0][0].T@factors[1][0], full_matrices=False)
    return roots, factors[0][1]@left, factors[1][1]@right.T


def fit(x, y, z=None, alpha_x=0., alpha_y=0., px=0, py=0, solver='primal'):
    """Train-only ridge fit with penalized-unit weights in original feature order.

    Alpha is dimensionless; tau is mean retained training eigenvalue; lambda is
    alpha*tau in covariance units. Zero penalty uses the same C2 support and
    minimum-norm convention. Model.state['rho'] is an internal C2 metric-adapter
    alias for objective_roots, NOT a claim that these are Pearson correlations.
    """
    ax, ay = penalty(alpha_x), penalty(alpha_y)
    if solver not in ('primal', 'dual') or any(type(v) is not int or v < 0 for v in (px, py)):
        raise ValueError('invalid ridge solver or PCA caps')
    original = c2.fit(x, y, z, px, py)
    state = dict(original.state); df = state['df']
    rx, ry = residual(original, x, 'x', z), residual(original, y, 'y', z)
    vx, vy = state['x_pca'], state['y_pca']
    reduced_x, reduced_y = rx@vx, ry@vy
    tx = np.sum(reduced_x**2)/(df*reduced_x.shape[1])
    ty = np.sum(reduced_y**2)/(df*reduced_y.shape[1])
    lx, ly = ax*tx, ay*ty
    if not np.isfinite([tx, ty, lx, ly, df*lx, df*ly]).all() or min(tx, ty) <= 0:
        raise ValueError('nonpositive or unrepresentable penalty scale')
    roots, a, b = (_primal if solver == 'primal' else _dual)(reduced_x, reduced_y, df, lx, ly)
    a, b = vx@a, vy@b
    signs = np.sign(a[np.argmax(abs(a), axis=0), np.arange(len(roots))])
    a *= signs; b *= signs
    # Normalize identification thresholds by the largest possible contraction,
    # not by raw ridge roots: uniformly strong penalties must not create ties.
    ex, ey = state['x_singular'][0]**2/df, state['y_singular'][0]**2/df
    scale = np.sqrt(ex/(ex+lx))*np.sqrt(ey/(ey+ly))
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError('unrepresentable ridge identification scale')
    normalized = roots/scale
    flags = np.zeros(len(roots), int)
    for i, value in enumerate(normalized):
        if value <= TOL: flags[i] |= c2.ZERO
        if any(i != j and abs(value-other) <= GAP for j, other in enumerate(normalized)):
            flags[i] |= c2.TIED
    xs, ys = rx@a, ry@b
    # Training score variance is generally less than one; do not alter weights.
    cx, cy = xs-xs.mean(0), ys-ys.mean(0)
    training_corr = np.sum(cx*cy, axis=0)/(np.linalg.norm(cx, axis=0)*np.linalg.norm(cy, axis=0))
    state['support_intersection'] = state.pop('forced')
    state.update(alpha_x=ax, alpha_y=ay, tau_x=tx, tau_y=ty, lambda_x=lx, lambda_y=ly,
                 objective_roots=roots, identifiability_scale=scale, rho=roots, flags=flags, x_weights=a, y_weights=b,
                 training_score_correlations=training_corr, estimator=PROTOCOL['protocol'])
    return c2.Model(MappingProxyType({key: c2.immutable(value) if isinstance(value, np.ndarray) else value
                                    for key, value in state.items()}))


@dataclass(frozen=True)
class NestedPlan:
    row_ids: tuple
    units: tuple
    assignments: tuple
    order: tuple
    subjects: tuple | None
    sources: tuple | None
    fixed: bool
    # Entries contain only labels on that outer-training parent, never outer-test labels.
    inner: tuple


def nested_plan(row_ids, units, assignments, order, inner, subjects=None, sources=None, fixed=False):
    """Validate and own nested metadata. inner[name]=(parent assignments, ordered levels).

    Parent order is the outer training indices in original row order. Inner
    folds are complementary K-fold, not arbitrary/excluded-row index lists.
    """
    if type(fixed) is not bool:
        raise ValueError('fixed must be boolean')
    outer = c2.grouped_splits(row_ids, units, assignments, order, subjects, sources, fixed)
    if set(inner) != {s.name for s in outer}:
        raise ValueError('inner plans must exactly cover outer parents')
    owned = []
    for split in outer:
        labels, levels = inner[split.name]
        sub = lambda v: None if v is None else [v[i] for i in split.train]
        c2.grouped_splits(sub(row_ids), sub(units), labels, levels, sub(subjects), sub(sources))
        owned.append((split.name, tuple(labels), tuple(levels)))
    return NestedPlan(tuple(row_ids), tuple(units), tuple(assignments), tuple(order),
                      None if subjects is None else tuple(subjects),
                      None if sources is None else tuple(sources), fixed, tuple(owned))


def splits(plan):
    """Revalidate even manually constructed records, and map inner local indices to global."""
    checked = nested_plan(plan.row_ids, plan.units, plan.assignments, plan.order,
                          {name: (labels, order) for name, labels, order in plan.inner},
                          plan.subjects, plan.sources, plan.fixed)
    if checked != plan:
        raise ValueError('noncanonical or duplicated nested metadata')
    outer = c2.grouped_splits(plan.row_ids, plan.units, plan.assignments, plan.order,
                              plan.subjects, plan.sources, plan.fixed)
    result = []
    for split, (_, labels, levels) in zip(outer, plan.inner):
        sub = lambda v: None if v is None else [v[i] for i in split.train]
        local = c2.grouped_splits(sub(plan.row_ids), sub(plan.units), labels, levels,
                                  sub(plan.subjects), sub(plan.sources))
        mapped = [c2.Split(s.name, c2.immutable(split.train[s.train]), c2.immutable(split.train[s.test]),
                           s.train_units, s.test_units) for s in local]
        result.append((split, mapped))
    return result


def grid(values):
    """Own an ordered grid. Order is the prespecified tie-break, never sorted by scores."""
    try:
        result = tuple((penalty(a), penalty(b)) for a, b in values)
    except (TypeError, ValueError) as error:
        raise ValueError('invalid candidate grid') from error
    if not result or len(set(result)) != len(result):
        raise ValueError('empty or duplicate candidate grid')
    return result


def select(values):
    """Require every inner fold; select first declared candidate within fixed tolerance of max."""
    values = np.asarray(values, float)
    if values.ndim != 2 or not all(values.shape) or np.isinf(values).any():
        raise ValueError('invalid selection scores')
    valid = np.isfinite(values).all(1)
    means = np.full(len(values), np.nan)
    means[valid] = values[valid].mean(1)
    if not valid.any(): return None, means
    maximum = means[valid].max()
    return int(np.flatnonzero(valid & (means >= maximum-TIE))[0]), means


def evaluate_split(x, y, z, split, pair, px, py, modes, solver):
    """Keep failed fits/projections, and retain model if only projection fails."""
    result = dict(name=split.name, train=split.train, test=split.test)
    try:
        model = fit(x[split.train], y[split.train], None if z is None else z[split.train],
                    *pair, px, py, solver)
        result['model'] = model
        held_z = None if z is None else z[split.test]
        xs = c2.project(model, x[split.test], 'x', held_z)
        ys = c2.project(model, y[split.test], 'y', held_z)
        values, flags = c2.metric(model, xs, ys, modes, split.test_units)
        result.update(xs=xs, ys=ys, values=values, flags=flags)
    except (ValueError, np.linalg.LinAlgError) as error:
        result.update(failure=str(error), values=np.full(modes, np.nan), flags=np.full(modes, FAILED))
    return result


def nested(x, y, z, plan, candidates, px=0, py=0, modes=1, solver='primal'):
    """Reference nested tuning; only the leading signed inner metric selects a pair.

    Return all candidate/inner records, selected index, fresh outer refit/result,
    and complete-fold outer metrics. No global winning pair or deployment fit.
    """
    x, y = c2.matrix(x), c2.matrix(y); z = None if z is None else c2.matrix(z)
    if len(x) != len(y) or len(x) != len(plan.row_ids) or (z is not None and len(z) != len(x)):
        raise ValueError('nested input row counts differ')
    if (type(modes) is not int or modes < 1 or any(type(v) is not int or v < 0 for v in (px, py))
            or solver not in ('primal', 'dual')):
        raise ValueError('invalid nested controls')
    candidates = grid(candidates); records = []
    for outer, inner in splits(plan):
        trials = [[evaluate_split(x, y, z, s, pair, px, py, 1, solver) for s in inner]
                  for pair in candidates]
        candidate_values = np.array([[s['values'][0] for s in trial] for trial in trials])
        chosen, means = select(candidate_values)
        record = dict(name=outer.name, train=outer.train, test=outer.test,
                      candidates=candidates, inner=trials, selection_means=means,
                      selection_count=np.isfinite(candidate_values).sum(1), selected=chosen)
        if chosen is None:
            record['outer'] = dict(failure='no eligible candidate', values=np.full(modes, np.nan),
                                   flags=np.full(modes, FAILED))
        else:
            record['outer'] = evaluate_split(x, y, z, outer, candidates[chosen], px, py, modes, solver)
        records.append(record)
    mean, count = c2.aggregate([r['outer']['values'] for r in records])
    return records, mean, count
