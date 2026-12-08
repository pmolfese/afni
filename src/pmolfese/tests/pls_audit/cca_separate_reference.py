"""C1 reference-only separate nuisance fitting and candidate sequential tests.

All arrays use row-major mathematical shapes. Scores belong to the input rows;
this object cannot estimate nuisance effects or project held-out observations.
See cca_separate_protocol.json for normalization and unvalidated inference scope.
"""
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import null_space, qr, svd, svdvals

PROTOCOL_PATH = Path(__file__).with_name('cca_separate_protocol.json')
PROTOCOL_SHA256 = '709658177052f9d70ca977b297b97d8152bcef2bf01e2610548c75a563092a82'
if hashlib.sha256(PROTOCOL_PATH.read_bytes()).hexdigest() != PROTOCOL_SHA256:
    raise RuntimeError('C1 reference protocol changed')
PROTOCOL = json.loads(PROTOCOL_PATH.read_text())
TOL, GAP = PROTOCOL['rank_tol'], PROTOCOL['gap_tol']


def matrix(value):
    """Own finite float32 input promoted to double, as in the production API."""
    with np.errstate(over='ignore', invalid='ignore'):
        out = np.asarray(value, dtype=np.float32).astype(float)
    if out.ndim != 2 or not all(out.shape) or not np.isfinite(out).all():
        raise ValueError('need a nonempty finite matrix')
    return out


def basis(z, n):
    """Return the normalized intercept-inclusive design and full residual basis."""
    design = np.ones((n, 1))/np.sqrt(n)
    if z is not None:
        z = matrix(z)
        if len(z) != n:
            raise ValueError('nuisance rows differ')
        centered = z-z.mean(0)
        scale = np.linalg.norm(centered, axis=0)
        scale[scale == 0] = 1
        design = np.column_stack((design, centered/scale))
    u, singular, _ = svd(design, full_matrices=True)
    rank = int(np.count_nonzero(singular > TOL*singular[0]))
    if n-rank < 2:
        raise ValueError('insufficient residual dimension')
    q = u[:, rank:]
    q *= np.sign(q[np.argmax(abs(q), axis=0), np.arange(q.shape[1])])
    return design, q, rank


def block(value, z, cap):
    """Residualize one block and retain its prespecified numerical/PCA support."""
    design, q, rank = basis(z, len(value))
    centered = value-value.mean(0)
    coordinates = q.T@centered
    excluded = np.linalg.norm(coordinates, axis=0) <= TOL*np.linalg.norm(centered, axis=0)
    coordinates[:, excluded] = 0
    u, singular, vt = svd(coordinates, full_matrices=False)
    numerical_rank = int(np.count_nonzero(singular > TOL*singular[0]))
    if not numerical_rank:
        raise ValueError('zero residual feature rank')
    retained = min(cap, numerical_rank) if cap else numerical_rank
    if retained < numerical_rank and singular[retained-1]-singular[retained] <= GAP*singular[retained-1]:
        raise ValueError('tied PCA cutoff')
    return dict(design=design, basis=q, nuisance_rank=rank, df=q.shape[1],
                residual=q@coordinates, coordinates=coordinates, excluded=excluded,
                rank=numerical_rank, retained=retained, u=u[:, :retained],
                singular=singular[:retained], v=vt[:retained].T)


def fit(x, y, zx=None, zy=None, px=0, py=0):
    """Fit separate residual blocks without pairing their unequal coordinate rows.

    Return owned arrays in a reference dictionary; callers treat it as immutable.
    Full bases bridge the two spaces in original-row geometry. Each side uses
    its own df for weight/score normalization; roots are Pearson correlations.
    """
    x, y = matrix(x), matrix(y)
    if len(x) != len(y) or any(type(c) is not int or c < 0 for c in (px, py)):
        raise ValueError('incompatible rows or PCA caps')
    bx, by = block(x, zx, px), block(y, zy, py)
    bridge = bx['basis'].T@by['basis']
    left, rho, right = svd(bx['u'].T@bridge@by['u'], full_matrices=False)
    a = (bx['v']/bx['singular'])@left*np.sqrt(bx['df'])
    b = (by['v']/by['singular'])@right.T*np.sqrt(by['df'])
    sign = np.sign(a[np.argmax(abs(a), axis=0), np.arange(len(rho))])
    a *= sign; b *= sign
    for item, weights in ((bx, a), (by, b)):
        item['weights'] = weights
        item['scores'] = item['residual']@weights
        denom = np.linalg.norm(item['residual'], axis=0)[:, None]*np.sqrt(item['df'])
        item['loadings'] = np.divide(item['residual'].T@item['scores'], denom,
                                     out=np.full(weights.shape, np.nan), where=denom > 0)
    union_s = svdvals(np.column_stack((bx['basis'], by['basis'])))
    union = int(np.count_nonzero(union_s > TOL*union_s[0]))
    return dict(x=bx, y=by, rho=np.minimum(rho, 1), bridge=bridge, union_dimension=union,
                forced=max(0, bx['retained']+by['retained']-union))


def maps(value, d, exact=False):
    """Validate an identity-first integer stream, including exact completeness."""
    rows = np.asarray(value)
    if (rows.ndim != 2 or rows.shape[0] == 0 or rows.shape[1] != d or
            not np.issubdtype(rows.dtype, np.integer)):
        raise ValueError('invalid integer map shape')
    if not np.array_equal(rows[0], np.arange(d)):
        raise ValueError('identity must be first')
    if not np.all(np.sort(rows, axis=1) == np.arange(d)):
        raise ValueError('map must be a bijection')
    if exact and (math.factorial(d) > 100000 or len(rows) != math.factorial(d) or
                  len({tuple(row) for row in rows}) != len(rows)):
        raise ValueError('incomplete or oversized exact map set')
    return rows.copy()


def exact_maps(d):
    if not isinstance(d, (int, np.integer)) or d < 2 or math.factorial(d) > 100000:
        raise ValueError('invalid or oversized exact dimension')
    return np.array(list(itertools.permutations(range(d))), dtype=int)


def completed_scores(model):
    """Complete coefficients in retained feature coordinates, not original nulls.

    Original-feature null directions may be discarded by PCA or rank reduction.
    Completing there would add zero/redundant score columns to sequential tails.
    """
    result = []
    for name in ('x', 'y'):
        b = model[name]
        coefficients = b['v'].T@b['weights']
        completed = np.column_stack((coefficients, null_space(coefficients.T)))
        result.append(b['coordinates']@b['v']@completed)
    return result


def inference(model, rows, exact=False):
    """Candidate one-sided residual-coordinate tests, not calibrated production.

    Return all tail statistics, inclusive counts, raw/closed p and M8b-style
    flags (1=tied cut, 2=unit family, 4=blocked closure). Never drop failures.
    """
    rows = maps(rows, model['x']['df'], exact)
    u, v = completed_scores(model)
    rho = model['rho']; k = len(rho)
    stats = np.full((len(rows), k), np.nan)
    flags = np.zeros(k, int); count = np.full(k, -1, int)
    p = np.full(k, np.nan); closed = np.full(k, np.nan)
    blocked = False
    for j in range(k):
        if model['forced'] or rho[0] >= 1-GAP:
            flags[j] = 2
        elif j and rho[j-1]-rho[j] <= GAP:
            flags[j] = 1
        if flags[j]:
            blocked = True
            continue
        qy = qr(model['y']['basis']@v[:, j:], mode='economic')[0]
        for i, row in enumerate(rows):
            qx = qr(model['x']['basis']@u[row, j:], mode='economic')[0]
            roots = svdvals(qx.T@qy)
            roots = np.where(roots >= 1-64*np.finfo(float).eps*len(qx), 1, roots)
            with np.errstate(divide='ignore'):
                stats[i, j] = -np.log1p(-roots**2).sum()
        if rho[j] <= TOL:
            stats[0, j] = 0
        tolerance = 64*np.finfo(float).eps*np.maximum(stats[:, j], stats[0, j])
        # Infinite null statistics always exceed a finite observed statistic.
        count[j] = np.count_nonzero(np.isinf(stats[:, j]) | (stats[:, j] >= stats[0, j]-tolerance))
        p[j] = count[j]/len(rows)
        if blocked:
            flags[j] |= 4
        else:
            closed[j] = max(p[:j+1])
    return dict(statistics=stats, count=count, p=p, pfwer=closed, flags=flags)
