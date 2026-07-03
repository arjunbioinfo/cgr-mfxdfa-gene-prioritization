"""Chaos Game Representation (CGR/fCGR) + two-dimensional multifractal detrended
cross-correlation analysis (2D MF-X-DFA) for candidate-gene prioritization.

Reference implementation of the method in:
    Mallikarjuna T, Thummadi NB, Vindal V, Manimaran P.
    "Prioritizing cervical cancer candidate genes using chaos game and
    fractal-based time series approach." Theory in Biosciences. 2024;143:183-193.
    doi:10.1007/s12064-024-00418-3

Pipeline (as described in the paper)
------------------------------------
1. Encode each gene (nucleotide sequence) with the Chaos Game Representation
   and convert the CGR image to a frequency CGR (fCGR) matrix at resolution
   k = 6, i.e. a 64 x 64 matrix. fCGR matrices are the same size regardless of
   sequence length, which lets genes of unequal length be cross-correlated.
2. Apply two-dimensional MF-X-DFA (Zhou 2008) to every pair of fCGR matrices to
   characterise multifractal and power-law cross-correlation behaviour.
3. From the generalized cross-correlation exponents h_ij(q), obtain the Renyi
   exponent tau_ij(q) = q*h_ij(q) - Df (Df = 2) and the singularity spectrum
   f_ij(alpha); the spectrum width measures the strength of multifractality.
4. Prioritize candidate genes by their cross-correlation with the known genes.

In the paper the gene sequences were retrieved from Ensembl with the biomaRt R
library and the CGR/fCGR step used an R (Bioconductor) package. This module is a
self-contained Python reimplementation; the CGR corner assignment, D_f = 2, the
plane detrending, and k = 6 follow the paper, while the scale set and the exact
prioritization threshold are left as parameters for you to match to the
manuscript.
"""
from __future__ import annotations

import numpy as np

# Vertices of the unit square (Jeffrey 1990), as used in the paper.
CGR_CORNERS = {
    "A": (0.0, 0.0),
    "T": (1.0, 0.0),
    "G": (1.0, 1.0),
    "C": (0.0, 1.0),
}


# ---------------------------------------------------------------------------
# Chaos Game Representation
# ---------------------------------------------------------------------------
def cgr(sequence, corners=None):
    """CGR walk of a nucleotide sequence as an (N, 2) array.

    P_i = 0.5 * (P_{i-1} + V_i), starting from the centre (0.5, 0.5), where V_i
    is the square vertex of the current nucleotide. Non-ACGT characters skip.
    """
    if corners is None:
        corners = CGR_CORNERS
    point = np.array([0.5, 0.5])
    out = []
    for base in str(sequence).upper():
        if base not in corners:
            continue
        point = 0.5 * (point + np.asarray(corners[base], dtype=float))
        out.append(point.copy())
    return np.asarray(out)


def fcgr(sequence, k=6, corners=None):
    """Frequency CGR: a ``2**k x 2**k`` matrix of k-mer occupancy (default 64x64).

    The fCGR matrix has the same shape for every sequence, independent of length.
    """
    pts = cgr(sequence, corners=corners)
    grid = 2 ** k
    mat = np.zeros((grid, grid), dtype=float)
    if len(pts) <= k:
        return mat
    for x, y in pts[k:]:
        col = min(int(x * grid), grid - 1)
        row = min(int((1.0 - y) * grid), grid - 1)
        mat[row, col] += 1.0
    return mat


# ---------------------------------------------------------------------------
# 2D MF-X-DFA (Zhou 2008)
# ---------------------------------------------------------------------------
def _cumsum2d(block):
    """Fragment surface I(p,q) = sum_{t1<=p, t2<=q} block(t1, t2)."""
    return np.cumsum(np.cumsum(block, axis=0), axis=1)


def _detrend_plane(surf):
    """Remove the least-squares plane m*p + n*q + r from a square surface."""
    s = surf.shape[0]
    p, q = np.mgrid[1:s + 1, 1:s + 1]
    A = np.column_stack([p.ravel(), q.ravel(), np.ones(p.size)])
    coef, *_ = np.linalg.lstsq(A, surf.ravel(), rcond=None)
    return surf - (A @ coef).reshape(surf.shape)


def mfxdfa(mat_i, mat_j, scales, q_values=(-4, -2, 0, 2, 4), Df=2):
    """Two-dimensional MF-X-DFA between two equal-sized matrices.

    Returns ``(Fq, hq, used_scales)`` where ``Fq[q]`` is the fluctuation function
    over the usable scales and ``hq[q]`` is the generalized cross-correlation
    exponent h_ij(q). With ``mat_i is mat_j`` this reduces to 2D MF-DFA.
    """
    a, b = mat_i.shape
    Fq = {q: [] for q in q_values}
    used = []
    for s in scales:
        a_s, b_s = a // s, b // s
        if a_s < 1 or b_s < 1 or s < 3:
            continue
        seg_cov = []
        for x in range(a_s):
            for z in range(b_s):
                bi = mat_i[x * s:(x + 1) * s, z * s:(z + 1) * s]
                bj = mat_j[x * s:(x + 1) * s, z * s:(z + 1) * s]
                di = _detrend_plane(_cumsum2d(bi))
                dj = _detrend_plane(_cumsum2d(bj))
                seg_cov.append(np.mean(di * dj))        # F^2_{x,z}(s)
        f2 = np.abs(np.asarray(seg_cov))                # covariance may be < 0
        used.append(s)
        for q in q_values:
            if q == 0:
                Fq[q].append(np.exp(0.5 * np.mean(np.log(f2 + 1e-30))))
            else:
                Fq[q].append(np.mean(f2 ** (q / 2.0)) ** (1.0 / q))

    logs = np.log(used)
    hq = {q: float(np.polyfit(logs, np.log(Fq[q]), 1)[0]) for q in q_values}
    return {q: np.asarray(v) for q, v in Fq.items()}, hq, used


def singularity_spectrum(hq, Df=2):
    """Legendre transform of h(q): returns (alpha, f(alpha), width)."""
    q = np.array(sorted(hq))
    h = np.array([hq[qi] for qi in q])
    tau = q * h - Df
    alpha = np.gradient(tau, q)
    f = q * alpha - tau
    return alpha, f, float(alpha.max() - alpha.min())


# ---------------------------------------------------------------------------
# Cross-correlation prioritization
# ---------------------------------------------------------------------------
def cross_correlation_exponent(mat_i, mat_j, scales, q=2, Df=2):
    """Single cross-correlation exponent h_ij(q) between two fCGR matrices."""
    _, hq, _ = mfxdfa(mat_i, mat_j, scales, q_values=(q,), Df=Df)
    return hq[q]


def prioritize(known_seqs, candidate_seqs, scales=(4, 8, 16, 32),
               k=6, q=2, Df=2):
    """Rank candidate genes by cross-correlation with the known genes.

    ``known_seqs`` / ``candidate_seqs`` are dicts ``{gene: sequence}``. For each
    candidate the cross-correlation exponent h(q) is computed against every known
    gene and averaged; candidates are returned sorted by that mean score.

    The exact selection threshold used in the paper is not reproduced here — use
    the returned scores with the criterion described in the manuscript.
    """
    known_fcgr = {g: fcgr(s, k=k) for g, s in known_seqs.items()}
    cand_fcgr = {g: fcgr(s, k=k) for g, s in candidate_seqs.items()}

    rows = []
    for cg, cmat in cand_fcgr.items():
        exps = [cross_correlation_exponent(cmat, kmat, scales, q=q, Df=Df)
                for kmat in known_fcgr.values()]
        rows.append((cg, float(np.mean(exps))))
    rows.sort(key=lambda r: r[1], reverse=True)
    return rows
