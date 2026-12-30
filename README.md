# Polynomial Worst-Start Mixing Time for the Critical 4-State 2D Swendsen–Wang Dynamics on Square Tori and Free Squares

Peiwei Wu and Qian Peng

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

December 28, 2026 · [Manuscript source](main.tex) · [Repository](https://github.com/zxcipo753/critical-2d-four-state-swendsen-wang-polynomial-mixing)

**The current manuscript is in `main.tex`.** This is an unreleased expansion. The [published PDF](https://zenodo.org/records/25696770/files/main.pdf) and the file `main.pdf` in the checkout contain only the earlier version. The source archive excludes that PDF.

## Results

At the critical point of the zero-field four-state Potts model, Theorem 1 gives polynomial inverse spectral gap and worst-start total variation mixing time on square tori and free squares. Each nearest-neighbour pair is counted once, so $e^{\beta_c}=3$ and $p_c=2/3$. A step is a full Swendsen–Wang update, one uniform-site Potts heat bath or one uniform-edge FK heat bath. The total variation threshold is $1/4$.

Theorem 2 treats every fixed real $1\le q\le4$. On any subgraph of either geometry with at least one edge, the bounds hold for FK heat bath and single-active-colour Chayes–Machta dynamics, uniformly in $0<p_e\le p_c(q)$. For $q=2,3,4$ they also hold for the two spin chains. Proposition 6.1 gives the dual bounds for bond dynamics on wired squares and full tori, and for Swendsen–Wang on full tori at integer $2\le q\le4$.

The critical results improve the quasi-polynomial bounds of Gheissari and Lubetzky for [four colours](https://doi.org/10.1002/cpa.21718) and for [real cluster weights](https://doi.org/10.1002/rsa.20868) on the stated geometries. The proof does not determine the dynamical exponent or handle arbitrary prescribed boundary colours.

## Reading the proof

- Section 3 restricts a conditional variance to a separating event. For bonds the key comparison holds for each trial predictor before minimization. Exploring from outside and forgetting the detailed crossing leaves a free domain.
- Section 4 splits this domain using [buffered crossings](https://doi.org/10.1017/fmp.2022.16). The extended rectangle in Figure 1 is used only to estimate a probability. The coupling explores the original rectangle.
- Section 5 gives contraction in two levels. Section 6 compares the dynamics and handles worst starts even when individual edge parameters approach zero or one.

## Finite checks

Run the following in the directory containing the source, with Python 3.8 or later, NumPy and assertions enabled.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 verify.py
```

The script uses no network, input data or random sampling. It checks pinned laws, restriction and exposure on small graphs, spin splits on all 64 induced subgraphs of a three-by-two rectangle, and scale rounding. Further checks cover a weighted restriction at $q=5/2$, Chayes–Machta detailed balance, comparison of quadratic forms and torus duality. Exact integer and rational tests are supplemented by floating-point comparisons. On the three-by-three torus the script enumerates 262,144 bond configurations and tests selected observables. Their relaxation-time lower bounds do not require diagonalizing the full transition matrix. All general results are proved analytically.

The figure and bibliography are included in the LaTeX source. Build in a separate directory to preserve the published PDF and the distribution checksums.

## Version history and scope

- **December 28, 2026** is the original release date. Versions 1.0.0 and [1.0.1](https://doi.org/10.5281/zenodo.25696770) have the same manuscript. The [1.0.1 release](https://github.com/zxcipo753/critical-2d-four-state-swendsen-wang-polynomial-mixing/releases/tag/v1.0.1) includes an optional partial Lean 4 companion. Its scope file identifies the hypotheses remaining in each reduction. None of the five numbered manuscript results is certified there in its full unconditional form.
- **December 30, 2026** is the date of this local expansion. Theorem 2, the direct random-cluster proof, the comparisons for varying parameters and Proposition 6.1 are additions to the released text. The earlier companion applies only to the earlier source and is distributed separately. No formal verification of the expansion is claimed.
