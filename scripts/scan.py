"""Per-residue perturbation scan of the anisotropic network model (ANM).

Each residue i is perturbed by adding its non-CA heavy atoms to the CA network (cutoff 15 A), and the
Hessian is reduced back onto the CA atoms (Schur complement, as prody.reduceModel). One eigen-solve per
residue gives the three per-residue quantities of the paper:

  essentiality        ESSA z-score of the mean shift of the 10 global-mode eigenvalues (prody ESSA, ANM)
  spectral_overlap    overlap of the perturbed and unperturbed 10-mode covariances (prody calcSpectralOverlap)
  relative_stiffness  change of the mean effective spring constant of residue i (prody calcMechStiff)

The results equal the prody 2.6 scans (essa.py, spec.py, mech.py) to ~1e-13; only the arithmetic is shared.
"""
import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh
from scipy.optimize import linear_sum_assignment
from scipy.sparse.linalg import eigsh
from scipy.stats import zscore

CUTOFF2 = 15.0 ** 2
N_MODES = 10
ZERO = 1e-6  # prody.utilities.eigtools.ZERO: eigenvalues below it are rigid-body modes


def _springs(a, b):
    """Off-diagonal ANM super-elements between point sets a (n,3) and b (m,3): (n,m,3,3)."""
    d = b[None] - a[:, None]
    r2 = (d ** 2).sum(-1)
    w = np.where((r2 <= CUTOFF2) & (r2 > 0), -1.0 / np.where(r2 > 0, r2, 1.0), 0.0)
    return w[..., None, None] * d[..., :, None] * d[..., None, :]


def _blocks(k):
    n, m = k.shape[:2]
    return k.transpose(0, 2, 1, 3).reshape(3 * n, 3 * m)


def hessian(xyz):
    k = _springs(xyz, xyz)
    k[np.arange(len(xyz)), np.arange(len(xyz))] = -k.sum(1)
    return _blocks(k)


def _keep_nonzero(w, v):
    nz = w >= ZERO
    assert (~nz).sum() == 6, f'{(~nz).sum()} zero eigenvalues, expected 6'
    return w[nz], v[:, nz]


def ref_modes(h):
    """Lowest 10 non-zero modes, exactly as prody ANM.calcModes(n_modes=10)."""
    return _keep_nonzero(*eigh(h, subset_by_index=[0, N_MODES + 5]))


def pert_modes(h):
    """Same modes by sparse shift-invert Lanczos; ~10x faster than dense eigh for large systems."""
    w, v = eigsh(sp.csc_matrix(h), k=N_MODES + 6, sigma=-1e-3, which='LM', tol=0)
    o = np.argsort(w)
    return _keep_nonzero(w[o], v[:, o])


def perturbed_hessian(h0, ca, extra):
    """CA Hessian after adding `extra` atoms (k,3) to the network and reducing them out."""
    kcb, kbb = _springs(ca, extra), _springs(extra, extra)
    kk = len(extra)
    kbb[np.arange(kk), np.arange(kk)] = -kbb.sum(1) - kcb.sum(0)
    s = np.flatnonzero(np.abs(kcb).sum((1, 2, 3)) > 0)      # CAs within the cutoff of the extra atoms
    hcb = _blocks(kcb[s])
    corr = -hcb @ np.linalg.inv(_blocks(kbb)) @ hcb.T
    for t, blk in enumerate(-kcb[s].sum(1)):                 # CA diagonal blocks gain the CA-extra springs
        corr[3 * t:3 * t + 3, 3 * t:3 * t + 3] += blk
    idx = (3 * s[:, None] + np.arange(3)).ravel()
    h = h0.copy()
    h[np.ix_(idx, idx)] += corr
    return h


def stiffness_column(ca, w, v, i):
    """Column i of prody calcMechStiff; the diagonal entry is NaN."""
    u = v.T.reshape(len(w), -1, 3)
    e = ca - ca[i]
    r = np.linalg.norm(e, axis=1)
    r[i] = 1.0
    cos = ((u - u[:, i:i + 1]) * (e / r[:, None])[None]).sum(-1)
    d = np.abs(np.sqrt(1.0 / w)[:, None] * cos)
    with np.errstate(invalid='ignore'):
        col = (w[:, None] * d).sum(0) / d.sum(0)
    col[i] = np.nan
    return col


def spectral_overlap(w0, v0, w, v):
    va, vb = 1.0 / w0, 1.0 / w
    diff = va.sum() + vb.sum() - 2 * (np.outer(va ** 0.5, vb ** 0.5) * (v0.T @ v) ** 2).sum()
    diff = 0.0 if diff < ZERO else diff ** 0.5
    return 1 - diff / np.sqrt(va.sum() + vb.sum())


def reference(ca):
    """Unperturbed model: Hessian, modes, and each residue's stiffness columns (diagonal NaN)."""
    h0 = hessian(ca)
    w0, v0 = ref_modes(h0)
    stiff = np.array([stiffness_column(ca, w0, v0, i) for i in range(len(ca))])
    return h0, w0, v0, stiff


def perturb(ref, ca, i, extra):
    """(eigenvalue shift %, spectral overlap, relative stiffness) for perturbing residue i."""
    h0, w0, v0, stiff = ref
    w, v = pert_modes(perturbed_hessian(h0, ca, extra))
    _, col = linear_sum_assignment(1 - np.abs(v0.T @ v))    # prody matchModes
    return (np.mean((w[col] - w0) / w0 * 100), spectral_overlap(w0, v0, w, v),
            np.nanmean(stiffness_column(ca, w, v, i)) - np.nanmean(stiff[i]))


def finish(shifts):
    """ESSA z-scores from the per-residue eigenvalue shifts."""
    return zscore(shifts)
