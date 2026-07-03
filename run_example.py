"""Self-contained, offline demo of the CGR + 2D MF-X-DFA pipeline.

Runs without network access: it builds synthetic gene sequences with different
base compositions, computes their fCGR matrices, runs 2D MF-X-DFA, and saves a
figure (fCGR image + multifractal singularity spectrum) to docs/example_output.png.

Run from the repository root:
    python run_example.py
"""
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cgr_mfdcca import fcgr, mfxdfa, singularity_spectrum, prioritize


def random_gene(length, weights, seed):
    rng = np.random.default_rng(seed)
    return "".join(rng.choice(list("ACGT"), size=length, p=weights))


def main():
    # Two loose "families" with different base compositions.
    known = {
        f"KNOWN{i}": random_gene(4000, [0.30, 0.20, 0.20, 0.30], seed=i)
        for i in range(3)
    }
    candidates = {
        "CAND_close": random_gene(3500, [0.31, 0.19, 0.21, 0.29], seed=101),
        "CAND_mid":   random_gene(3000, [0.25, 0.25, 0.25, 0.25], seed=102),
        "CAND_far":   random_gene(4200, [0.15, 0.35, 0.35, 0.15], seed=103),
    }

    scales = [4, 8, 16, 32]
    q_values = list(range(-4, 5))

    ranking = prioritize(known, candidates, scales=scales)
    print("Candidate ranking (mean cross-correlation exponent with known genes):")
    for gene, score in ranking:
        print(f"  {gene:12s}  {score:.4f}")

    # Multifractal spectrum of one representative cross-correlation.
    mat_c = fcgr(candidates["CAND_close"], k=6)
    mat_k = fcgr(list(known.values())[0], k=6)
    _, hq, _ = mfxdfa(mat_c, mat_k, scales, q_values=q_values)
    alpha, f_alpha, width = singularity_spectrum(hq)
    print(f"\nCross singularity-spectrum width (CAND_close vs KNOWN0): {width:.3f}")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    im = ax1.imshow(np.log1p(mat_c), cmap="viridis")
    ax1.set_title("fCGR (k=6) of CAND_close")
    ax1.set_xticks([]); ax1.set_yticks([])
    fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04, label="log(1+count)")

    ax2.plot(alpha, f_alpha, "o-")
    ax2.set_title("Cross multifractal spectrum f(alpha)")
    ax2.set_xlabel("alpha")
    ax2.set_ylabel("f(alpha)")
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    out_path = os.path.join(os.path.dirname(__file__), "example_output.png")
    fig.savefig(out_path, dpi=120, bbox_inches="tight")
    print(f"\nFigure saved to {os.path.normpath(out_path)}")


if __name__ == "__main__":
    main()
