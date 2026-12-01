"""Exploratory delta-method angular SE for studentized PLS bootstrap cones.

This is not a production API. Subject influence contributions are independent
across groups and retain the complete condition profile within each subject.
The SVD differential is obtained by differentiating R R' u_j=s_j**2 u_j;
the component orthogonal to thin U is (I-UU') dR v_j / s_j. No distributional
or coverage claim follows from this first-order calculation alone.
"""
import numpy as np
from investigate_intervals import cross_blocks


def cross_influences(blocks, mode, norm):
    """Return [batch,subject,cell*Y,feature] centered SE contributions.

    Use the sample covariance of cluster influence functions divided by group
    size: each influence is divided by sqrt(n_g*(n_g-1)). Covariance R has
    its additional n_g/(n_g-1) factor; correlation differentiates both scales.
    Thus a sum of squared subject contributions estimates sampling variance,
    without treating repeated condition rows as independent observations.
    """
    batch = len(blocks[0])
    nc = blocks[0].shape[2]
    width = nc*(1 if mode == "task" else 2)
    total = sum(b.shape[1] for b in blocks)
    influences = np.zeros((batch, total, width*len(blocks), 3))
    offset = 0
    for g, block in enumerate(blocks):
        n = block.shape[1]
        x = block[..., :3]
        xc = x-x.mean(axis=1, keepdims=True)
        if mode == "task":
            contribution = (xc-xc.mean(axis=2, keepdims=True))/np.sqrt(n*(n-1))
        else:
            y = block[..., 3:]
            yc = y-y.mean(axis=1, keepdims=True)
            if norm == "correlation":
                xc = xc/x.std(axis=1, ddof=1, keepdims=True)
                yc = yc/y.std(axis=1, ddof=1, keepdims=True)
                products = yc[..., :, None]*xc[..., None, :]
                r = products.sum(axis=1)/(n-1)
                contribution = products-.5*r[:, None]*(yc[..., :, None]**2+xc[..., None, :]**2)
            else:
                products = yc[..., :, None]*xc[..., None, :]
                contribution = products-products.mean(axis=1, keepdims=True)
            contribution = contribution.reshape(batch, n, width, 3)*np.sqrt(n/(n-1))/(n-1)
        influences[:, offset:offset+n, g*width:(g+1)*width] = contribution
        offset += n
    return influences


def angular_se(blocks, mode, norm):
    """Return root trace of unit-U differential covariance for each thin mode.

    Tied or zero singular values yield NaN. The caller must additionally apply
    the existing, stricter numerical-gap and matching policy before use.
    """
    cross = cross_blocks(blocks, mode, norm)
    u, s, vt = np.linalg.svd(cross, full_matrices=False)
    dr = cross_influences(blocks, mode, norm)
    drv = np.einsum("bscp,bjp->bscj", dr, vt)
    f = np.einsum("bci,bscj->bsij", u, drv)
    result = np.full_like(s, np.nan)
    for j in range(s.shape[1]):
        gap = s[:, j, None]**2-s**2
        gap[:, j] = 1
        good = (s[:, j] > 0) & (gap != 0).all(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            coeff = (s[:, j, None, None]*f[:, :, :, j]+s[:, None, :]*f[:, :, j, :])/gap[:, None, :]
            coeff[:, :, j] = 0
            du = np.einsum("bci,bsi->bsc", u, coeff)
            du += (drv[:, :, :, j]-np.einsum("bci,bsi->bsc", u, f[:, :, :, j]))/s[:, j, None, None]
            se = np.sqrt(np.sum(du**2, axis=(1, 2)))
        result[good, j] = se[good]
    return result
