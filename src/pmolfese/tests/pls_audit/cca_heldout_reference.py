"""Reference-only C2 frozen transforms and grouped evaluation; not a C API.

Training entry points receive training matrices only. Projection receives a
single block and frozen state. Group membership is constructed from metadata,
never from outcomes. See cca_heldout_protocol.json and the 3dCCA plan.
"""
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
from types import MappingProxyType

import numpy as np
from scipy.linalg import svd

PROTOCOL_PATH = Path(__file__).with_name('cca_heldout_protocol.json')
PROTOCOL_SHA256 = '572fae93707018a7befffe5e334bfee3cff151c69d34d4773d74eccb63fa4c1c'
if hashlib.sha256(PROTOCOL_PATH.read_bytes()).hexdigest() != PROTOCOL_SHA256:
    raise RuntimeError('C2 reference protocol changed')
PROTOCOL = json.loads(PROTOCOL_PATH.read_text())
TOL, GAP = PROTOCOL['rank_tol'], PROTOCOL['gap_tol']
MISSING, ZERO, TIED, TOO_SMALL, CONSTANT = 1, 2, 4, 8, 16


def matrix(value):
    """Own finite float-input data with double arithmetic, matching existing CCA."""
    with np.errstate(over='ignore', invalid='ignore'):
        out = np.asarray(value, dtype=np.float32).astype(float)
    if out.ndim != 2 or not all(out.shape) or not np.isfinite(out).all():
        raise ValueError('need a nonempty finite matrix')
    return out


def immutable(value):
    out = np.array(value, copy=True)
    out.setflags(write=False)
    return out


@dataclass(frozen=True)
class Split:
    name: str
    train: np.ndarray
    test: np.ndarray
    train_units: int
    test_units: int


def grouped_splits(row_ids, units, assignments, order, subjects=None, sources=None, fixed=False):
    """Build complement folds from explicit labels, rejecting known identity leaks.

    Source identities must already resolve dataset path aliases and brick IDs.
    They are opaque strings here, not image-content hashes. Subject/source IDs
    may repeat inside one unit. Fitting remains row-weighted, including for
    unequal-size groups. Every returned index list preserves input-row order.
    """
    n = len(row_ids)
    vectors = [row_ids, units, assignments, order]
    vectors += [v for v in (subjects, sources) if v is not None]
    if any(not isinstance(s, str) or not s for vector in vectors for s in vector):
        raise ValueError('empty/nontext identity or fold label')
    if n < 1 or len(set(row_ids)) != n or len(set(order)) != len(order) or len(order) < 2:
        raise ValueError('duplicate IDs/folds or insufficient folds')
    if any(len(v) != n for v in [units, assignments] + [v for v in (subjects, sources) if v is not None]):
        raise ValueError('membership size mismatch')
    if set(assignments) != set(order):
        raise ValueError('unknown or empty declared fold')
    unit_fold = {}
    for unit, fold in zip(units, assignments):
        if unit in unit_fold and unit_fold[unit] != fold:
            raise ValueError('unit split across folds')
        unit_fold[unit] = fold
    for identities in (subjects, sources):
        owner = {}
        if identities is None:
            continue
        for identity, unit in zip(identities, units):
            if identity in owner and owner[identity] != unit:
                raise ValueError('subject/source identity crosses units')
            owner[identity] = unit
    if fixed and tuple(order) != ('train', 'test'):
        raise ValueError('fixed split requires explicit train/test labels')
    plans = []
    for name in (['test'] if fixed else order):
        test = np.array([i for i, a in enumerate(assignments) if a == name], int)
        train = np.array([i for i, a in enumerate(assignments) if a != name], int)
        nt = len({units[i] for i in train}); ne = len({units[i] for i in test})
        if min(nt, ne) < 2:
            raise ValueError('need at least two training and test units')
        plans.append(Split(name, immutable(train), immutable(test), nt, ne))
    return plans


@dataclass(frozen=True)
class Model:
    state: object


def fit(x, y, z=None, px=0, py=0):
    """Fit all nuisance/PCA/rank/CCA state from training rows only.

    Nuisance is fit to centered training features, avoiding subtraction of large
    fitted intercepts. Its normalized design includes 1/sqrt(ntrain). Explaining
    a feature removes it for ALL subsequent projections, even if it varies in
    held-out data. No variance scaling, imputation, tuning or row rotation occurs.
    """
    x, y = matrix(x), matrix(y)
    n = len(x)
    if n != len(y) or any(not isinstance(cap, int) or cap < 0 for cap in (px, py)):
        raise ValueError('incompatible rows or PCA caps')
    state = dict(n=n, p=x.shape[1], q=y.shape[1], px=px, py=py, nuisance=z is not None)
    if z is None:
        design = np.ones((n, 1))/np.sqrt(n)
        rank = 1; inverse = design.T
        state.update(zmean=np.empty(0), zscale=np.empty(0), design_projector=np.ones((1, 1)))
    else:
        z = matrix(z)
        if len(z) != n:
            raise ValueError('nuisance rows differ')
        mean = z.mean(0); scale = np.linalg.norm(z-mean, axis=0)
        scale[scale == 0] = 1
        design = np.column_stack((np.ones(n)/np.sqrt(n), (z-mean)/scale))
        u, singular, vt = svd(design, full_matrices=False)
        rank = int(np.count_nonzero(singular > TOL*singular[0]))
        inverse = (vt[:rank].T/singular[:rank])@u[:, :rank].T
        state.update(zmean=mean, zscale=scale, design_projector=vt[:rank].T@vt[:rank])
    df = n-rank
    if df < 2:
        raise ValueError('insufficient training residual dimension')
    state.update(nuisance_rank=rank, df=df)
    factors = []
    for name, value, cap in [('x', x, px), ('y', y, py)]:
        mean = value.mean(0); centered = value-mean
        beta = inverse@centered if z is not None else np.zeros((1, value.shape[1]))
        residual = centered-design@beta
        excluded = np.linalg.norm(residual, axis=0) <= TOL*np.linalg.norm(centered, axis=0)
        residual[:, excluded] = 0
        u, singular, vt = svd(residual, full_matrices=False)
        numerical_rank = min(df, int(np.count_nonzero(singular > TOL*singular[0])))
        if not numerical_rank:
            raise ValueError('zero training feature rank')
        retained = min(cap, numerical_rank) if cap else numerical_rank
        if retained < numerical_rank and singular[retained-1]-singular[retained] <= GAP*singular[retained-1]:
            raise ValueError('tied PCA cutoff')
        state.update({name+'_mean': mean, name+'_beta': beta, name+'_excluded': excluded,
                      name+'_singular': singular, name+'_pca': vt[:retained].T,
                      name+'_rank': numerical_rank, name+'_retained': retained})
        factors.append((u[:, :retained], vt[:retained].T/singular[:retained]))
    left, rho, right = svd(factors[0][0].T@factors[1][0], full_matrices=False)
    a = factors[0][1]@left*np.sqrt(df); b = factors[1][1]@right.T*np.sqrt(df)
    signs = np.sign(a[np.argmax(abs(a), axis=0), np.arange(len(rho))])
    a *= signs; b *= signs
    flags = np.zeros(len(rho), int)
    for i in range(len(rho)):
        if rho[i] <= TOL: flags[i] |= ZERO
        if any(i != j and abs(rho[i]-rho[j]) <= GAP for j in range(len(rho))): flags[i] |= TIED
    state.update(x_weights=a, y_weights=b, rho=np.minimum(rho, 1), flags=flags,
                 forced=max(0, state['x_retained']+state['y_retained']-df))
    return Model(MappingProxyType({key: immutable(value) if isinstance(value, np.ndarray) else value
                                   for key, value in state.items()}))


def new_design(model, z, n):
    """Apply frozen nuisance scaling and reject unidentifiable new design rows."""
    s = model.state
    if s['nuisance']:
        if z is None:
            raise ValueError('missing held-out nuisance')
        z = matrix(z)
        if len(z) != n or z.shape[1] != len(s['zmean']):
            raise ValueError('held-out nuisance dimensions differ')
        design = np.column_stack((np.ones(n)/np.sqrt(s['n']), (z-s['zmean'])/s['zscale']))
        outside = design-design@s['design_projector']
        if np.any(np.linalg.norm(outside, axis=1) > TOL*np.maximum(1, np.linalg.norm(design, axis=1))):
            raise ValueError('held-out nuisance outside training estimable space')
    else:
        if z is not None:
            raise ValueError('unexpected held-out nuisance')
        design = np.ones((n, 1))/np.sqrt(s['n'])
    return design


def project(model, value, block, z=None):
    """Project ONE new block; the other block's held-out outcomes are inaccessible."""
    if block not in ('x', 'y'):
        raise ValueError('unknown score block')
    value = matrix(value); s = model.state
    if value.shape[1] != s['p' if block == 'x' else 'q']:
        raise ValueError('held-out feature dimensions differ')
    residual = value-s[block+'_mean']-new_design(model, z, len(value))@s[block+'_beta']
    residual[:, s[block+'_excluded']] = 0
    return residual@s[block+'_weights']


def metric(model, xs, ys, modes, test_units):
    """Signed foldwise Pearson correlations; metric centering never changes scores.

    Missing/training-zero/tied/too-small/constant modes stay explicitly undefined.
    A training unit root alone does not invalidate an out-of-sample association;
    structural intersections are recorded by the model, not inference p-values.
    """
    if (not isinstance(modes, int) or modes < 1 or xs.ndim != 2 or
            xs.shape != ys.shape or xs.shape[1] != len(model.state['rho']) or
            not np.isfinite(xs).all() or not np.isfinite(ys).all()):
        raise ValueError('invalid metric request')
    result = np.full(modes, np.nan); flags = np.zeros(modes, int)
    for k in range(modes):
        if k >= len(model.state['rho']):
            flags[k] |= MISSING
        else:
            flags[k] |= model.state['flags'][k]
        if len(xs) < 3 or test_units < 2: flags[k] |= TOO_SMALL
        if flags[k]: continue
        a = xs[:, k]-xs[:, k].mean(); b = ys[:, k]-ys[:, k].mean()
        na = np.linalg.norm(a); nb = np.linalg.norm(b)
        if na <= TOL*max(1, np.linalg.norm(xs[:, k])) or nb <= TOL*max(1, np.linalg.norm(ys[:, k])):
            flags[k] |= CONSTANT
            continue
        result[k] = np.clip(np.dot(a/na, b/nb), -1, 1)
    return result, flags


def aggregate(values):
    """Equal-fold mean only with complete finite coverage; never drop bad folds."""
    values = np.asarray(values, float)
    if values.ndim != 2 or not all(values.shape):
        raise ValueError('invalid fold metric matrix')
    count = np.isfinite(values).sum(0)
    out = np.full(values.shape[1], np.nan)
    valid = count == len(values)
    out[valid] = values[:, valid].mean(0)
    return out, count


def evaluate(x, y, z, plans, px=0, py=0, modes=1):
    """Evaluate grouped_splits plans; keep failures, which block aggregation.

    Validate structural indices defensively here. Identity/unit validation is
    the planner's responsibility and cannot be recovered from numeric matrices.
    """
    x, y = matrix(x), matrix(y)
    z = None if z is None else matrix(z)
    if len(x) != len(y) or (z is not None and len(z) != len(x)):
        raise ValueError('evaluation row counts differ')
    if not isinstance(modes, int) or modes < 1 or not plans:
        raise ValueError('invalid evaluation request')
    for split in plans:
        indices = np.r_[split.train, split.test]
        if (indices.dtype.kind not in 'iu' or split.train.ndim != 1 or split.test.ndim != 1 or
                not np.array_equal(np.sort(indices), np.arange(len(x))) or
                min(split.train_units, split.test_units) < 2):
            raise ValueError('invalid complementary fold indices/units')
    records = []
    for split in plans:
        record = dict(name=split.name, train=split.train, test=split.test)
        try:
            model = fit(x[split.train], y[split.train], None if z is None else z[split.train], px, py)
            record['model'] = model
            held_z = None if z is None else z[split.test]
            xs = project(model, x[split.test], 'x', held_z)
            ys = project(model, y[split.test], 'y', held_z)
            values, flags = metric(model, xs, ys, modes, split.test_units)
            record.update(model=model, xs=xs, ys=ys, values=values, flags=flags)
        except (ValueError, np.linalg.LinAlgError) as error:
            record.update(failure=str(error), values=np.full(modes, np.nan))
        records.append(record)
    mean, count = aggregate([r['values'] for r in records])
    return records, mean, count


def fingerprint(model):
    """Hash every fitted array/control, not just correlations, for leakage tests."""
    state = {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in model.state.items()}
    return hashlib.sha256(json.dumps(state, sort_keys=True, allow_nan=False).encode()).hexdigest()
