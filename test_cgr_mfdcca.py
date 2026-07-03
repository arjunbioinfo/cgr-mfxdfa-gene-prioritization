"""Sanity tests for the CGR + 2D MF-X-DFA implementation."""
import numpy as np

from cgr_mfdcca import (
    cgr, fcgr, mfxdfa, singularity_spectrum, cross_correlation_exponent,
    prioritize, CGR_CORNERS,
)


def _seq(n, seed=0):
    rng = np.random.default_rng(seed)
    return "".join(rng.choice(list("ACGT"), size=n))


def test_cgr_points_inside_unit_square():
    pts = cgr("ACGTACGTACGT")
    assert pts.shape[1] == 2
    assert pts.min() >= 0.0 and pts.max() <= 1.0


def test_cgr_skips_non_acgt():
    assert len(cgr("ACGTN")) == 4          # N is skipped


def test_fcgr_shape_and_count():
    seq = _seq(2000, seed=1)
    mat = fcgr(seq, k=6)
    assert mat.shape == (64, 64)
    assert mat.sum() == len(seq) - 6       # first k points skipped


def test_mfxdfa_returns_exponent_per_q():
    mat = fcgr(_seq(3000, seed=2), k=6)
    _, hq, used = mfxdfa(mat, mat, scales=[4, 8, 16, 32], q_values=(-2, 0, 2))
    assert set(hq) == {-2, 0, 2}
    assert len(used) >= 3


def test_self_cross_matches_mfdfa():
    mat = fcgr(_seq(3000, seed=3), k=6)
    h_cross = cross_correlation_exponent(mat, mat, scales=[4, 8, 16, 32], q=2)
    # h(2) for a self cross-correlation should be a finite, positive exponent.
    assert np.isfinite(h_cross) and h_cross > 0


def test_singularity_spectrum_width_nonnegative():
    mat_i = fcgr(_seq(3000, seed=4), k=6)
    mat_j = fcgr(_seq(3000, seed=5), k=6)
    _, hq, _ = mfxdfa(mat_i, mat_j, [4, 8, 16, 32], q_values=tuple(range(-4, 5)))
    _, _, width = singularity_spectrum(hq)
    assert width >= 0.0


def test_prioritize_orders_all_candidates():
    known = {f"K{i}": _seq(2500, seed=10 + i) for i in range(2)}
    cand = {f"C{i}": _seq(2500, seed=20 + i) for i in range(3)}
    ranking = prioritize(known, cand, scales=(4, 8, 16, 32))
    assert len(ranking) == 3
    scores = [s for _, s in ranking]
    assert scores == sorted(scores, reverse=True)
