# Dujella’s Problem on Linear Diophantine Quadruples (1993)

**Question.** Fix integers $a$ and $b$. Can we choose four distinct linear polynomials with integer coefficients so that adding $aX+b$ to **each of the six pairwise products** gives a square in $\mathbb Z[X]$? This is the all-linear case of [Dujella’s question in §6](https://doi.org/10.4064/aa-65-1-15-27).

**This work.** The paper gives finite tests for existence and classifies the solutions. The accompanying Python programs reproduce examples and a density calculation.

**Taoyu Zhu** · Preprint · 18 December 2026 · [Zenodo v1: 10.5281/zenodo.25365169](https://doi.org/10.5281/zenodo.25365169)

1. Biomedical Pioneering Innovation Center (BIOPIC), Peking University, Beijing 100871, China
2. Ourproof

[Linear Diophantine quadruples for an arithmetic progression (PDF)](main.pdf) · [LaTeX source](main.tex) · [Examples](examples.py) · [Density calculation](density.py)

## Why the step matters

A change of variable can remove a common divisor of the slopes, but it changes the prescribed step. We therefore distinguish ordinary existence from canonical existence, which requires the step and the four slopes to have joint gcd one.

For example, doubling the variable in a known quadruple for $14X+11$ gives a quadruple for $28X+11$. The classification shows that every quadruple at the doubled step and offset 11 has content two. In particular none is canonical.

## Guide to the paper

- Sections 2–4 recover the distinguished pair, parametrise the classes up to permutation and simultaneous negation, and give two finite existence tests.
- Sections 5–7 treat coprime square residues, count the classes and explain which solutions Dujella's families generate.
- Section 8 records the scope of the separate Lean 4 development. The two existence tests (Theorem 9) and the classification for coprime square residues (Theorem 14) are formalised. The full parametrisation, counts and comparison with the earlier families are mathematical proofs in the paper. This repository contains the manuscript and computational supplements, not the Lean source.
- Appendices A–D study the first missing square, its distribution, and the density of half-steps that admit all square offsets without the canonical restriction.

## Reproduction

The source is self-contained, including the diagram and bibliography. Use pdfLaTeX with TikZ and Latin Modern (tested with TeX Live 2023). Compile three times to resolve the cross-references and table of contents.

```sh
for i in 1 2 3; do pdflatex -no-shell-escape -halt-on-error main.tex || exit 1; done
```

The two Python programs use only the standard library (Python 3.9 or later; tested with 3.13.9). They require no random seed or input data.

```sh
python3 -I -B examples.py
python3 -I -B density.py --cap 1000000
```

`examples.py` compares coefficients on the six edges, enumerates splits in the worked cases and checks the numerical examples in Appendices A and B. The tuples printed are `(g, f, k, s, t, content)`. The final moment check gives `R(1000000) = 16` and `S(1000000) = 1795416`.

`density.py` implements the finite calculation in Appendix D with integer arithmetic and outward rounding. At the indicated cutoff it returns lower and upper endpoints `0.090856179084242781894751855945` and `0.090856628874598255495377213438`. The proof that these enclose the natural density is in the paper.

To check the distributed files before rebuilding, run `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`. A rebuilt PDF may differ in timestamps or TeX metadata.
