# Chaos game + multifractal cross-correlation gene prioritization

[![CI](https://github.com/arjunbioinfo/cgr-mfxdfa-gene-prioritization/actions/workflows/ci.yml/badge.svg)](https://github.com/arjunbioinfo/cgr-mfxdfa-gene-prioritization/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.8%2B-blue.svg)](https://www.python.org/)
[![Paper DOI](https://img.shields.io/badge/paper-10.1007%2Fs12064--024--00418--3-blue.svg)](https://doi.org/10.1007/s12064-024-00418-3)
[![Software DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21167708.svg)](https://doi.org/10.5281/zenodo.21167708)

Reference implementation of the alignment-free gene-prioritization method from:

> **T Mallikarjuna**, Thummadi NB, Vindal V, Manimaran P.
> *Prioritizing cervical cancer candidate genes using chaos game and fractal-based time series approach.*
> **Theory in Biosciences.** 2024;143:183–193.
> doi:[10.1007/s12064-024-00418-3](https://doi.org/10.1007/s12064-024-00418-3)

## Overview

Each gene (nucleotide sequence) is turned into a **Chaos Game Representation
(CGR)** and then a **frequency CGR (fCGR)** matrix at resolution `k = 6`
(a 64 × 64 matrix). Because every fCGR matrix has the same size regardless of
sequence length, genes of unequal length can be compared directly.

**Two-dimensional MF-X-DFA** (multifractal detrended cross-correlation analysis,
Zhou 2008) is then applied to every pair of fCGR matrices to characterise their
multifractal nature and power-law cross-correlation. From the generalized
cross-correlation exponents `h_ij(q)` the method derives the Renyi exponent
`τ_ij(q) = q·h_ij(q) − D_f` (with `D_f = 2`) and the singularity spectrum
`f_ij(α)`, whose width measures the strength of multifractality. Candidate genes
that show strong cross-correlation with known cancer genes are prioritized.

Applied to cervical cancer, the method surfaced 16 candidate genes cross-correlated
with known genes, six of which (CDH2, PAIP1, BRAF, EPB41L3, OSMR, RUNX1) were
highlighted after functional-enrichment and survival analysis.

## Contents

```
.
├── cgr_mfdcca.py          # library: CGR/fCGR, 2D MF-X-DFA, spectrum, prioritization
├── run_example.py         # offline demo: fCGR + multifractal spectrum figure
├── test_cgr_mfdcca.py     # unit tests (run with pytest)
├── example_output.png     # figure produced by the example
├── requirements.txt
├── CITATION.cff
├── LICENSE
└── README.md
```

## Getting started

```bash
git clone https://github.com/arjunbioinfo/cgr-mfxdfa-gene-prioritization.git
cd cgr-mfxdfa-gene-prioritization
pip install -r requirements.txt
python run_example.py
```

The offline demo builds synthetic genes, computes their fCGR matrices, runs
2D MF-X-DFA, and saves this figure (fCGR image + cross multifractal spectrum):

![Example output: fCGR matrix and multifractal singularity spectrum](example_output.png)

## Library usage

```python
from cgr_mfdcca import fcgr, mfxdfa, singularity_spectrum, prioritize

known      = {"GENE_A": "ACGT...", "GENE_B": "ACGT..."}   # known cancer genes
candidates = {"CAND_1": "ACGT...", "CAND_2": "ACGT..."}   # candidate genes

# Rank candidates by cross-correlation with the known genes.
ranking = prioritize(known, candidates, scales=(4, 8, 16, 32))

# Or inspect one pair directly.
Fq, hq, scales = mfxdfa(fcgr(known["GENE_A"]), fcgr(candidates["CAND_1"]),
                        scales=[4, 8, 16, 32], q_values=range(-4, 5))
alpha, f_alpha, width = singularity_spectrum(hq)
```

## Fidelity notes

This is a self-contained **Python reimplementation**. In the paper, gene
sequences were retrieved from Ensembl with the **biomaRt** R library and the
CGR/fCGR step used an **R (Bioconductor)** package. The CGR corner assignment
(A, T, G, C), the fCGR resolution `k = 6` (64 × 64), the plane detrending, and
`D_f = 2` follow the paper. The scale set and the exact numerical threshold used
to call a candidate "cross-correlated" are exposed as parameters — confirm them
against the manuscript before reporting results. Sequence retrieval (biomaRt) and
the downstream functional-enrichment / survival analyses (clusterProfiler,
KM-plotter) are out of scope for this repository.

## Citation

```bibtex
@article{mallikarjuna2024cgr,
  title   = {Prioritizing cervical cancer candidate genes using chaos game and fractal-based time series approach},
  author  = {Mallikarjuna, T. and Thummadi, N. B. and Vindal, Vaibhav and Manimaran, P.},
  journal = {Theory in Biosciences},
  volume  = {143},
  pages   = {183--193},
  year    = {2024},
  doi     = {10.1007/s12064-024-00418-3}
}
```

## Author

**Mallikarjuna Thippana, PhD** — Computational Biologist, Karolinska Institutet  
[Portfolio](https://arjunbioinfo.github.io/) · [ORCID](https://orcid.org/0000-0001-8485-8626) · [Google Scholar](https://scholar.google.com/citations?user=NpLUj68AAAAJ) · [GitHub](https://github.com/arjunbioinfo)
