# Polynomial Worst-Start Mixing Time for the Critical 4-State 2D Swendsen–Wang Dynamics on Square Tori and Free Squares

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
December 28, 2026 · [Manuscript](main.pdf) · [LaTeX source](main.tex) · [Repository](https://github.com/zxcipo753/critical-2d-four-state-swendsen-wang-polynomial-mixing)

## Result

For the zero-field four-state Potts model, each nearest-neighbour pair is counted once, so the critical parameters are $e^{\beta_c}=3$ and $p_c=2/3$. On the $n\times n$ torus and the square with free sides, Theorem 1 bounds both the inverse spectral gap and the worst-start total variation mixing time at threshold $1/4$ by a polynomial in $n$. Time is counted in full Swendsen–Wang updates, individual uniform-site Potts heat-bath updates or individual uniform-edge FK heat-bath updates.

The result improves the [quasi-polynomial upper bound of Gheissari and Lubetzky](https://doi.org/10.1002/cpa.21718) at four colours on these geometries. It leaves the exact Swendsen–Wang dynamical exponent and logarithmic corrections open. The theorem does not cover arbitrary prescribed boundary colours or general noninteger cluster weights.

## Reading the proof

- Section 3 bounds the cost of restricting a conditional variance to a closed cut. Exploring from outside and retaining only the reached set and its spins gives a free interior.
- Section 4 splits any such interior using [buffered crossing estimates](https://doi.org/10.1017/fmp.2022.16). The extended rectangle in Figure 1 is used only to estimate a probability. The coupling explores the original rectangle.
- Section 5 obtains a fixed cost per scale and contraction in two levels. Section 6 compares the three chains and converts the gap bounds into worst-start bounds.

## Reproduction

Run these commands from the package directory with assertions enabled. Check the distributed files before rebuilding because a fresh PDF can have a different creation time and digest.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 verify.py
tectonic main.tex
```

The script requires Python 3.8 or later and NumPy. It runs offline without data files or random sampling. The bibliography and figure are included in the LaTeX source. Tectonic may download TeX packages on its first run.

## What the script checks

The [verifier](verify.py) enumerates pinned path laws, checks the restriction and exposure inequalities on a short path, and tests the block comparison on all 64 induced subgraphs of a three-by-two rectangle. On small graphs it compares the spin and bond spectra and heat-bath forms and computes worst-start total variation for the spin Swendsen–Wang chain. It also checks sample cuts and scale rounding, including every integer scale from 10,000 through 100,000.

The script includes additional two- and three-colour tests and experiments with bond observables. Its four-state three-by-three torus test enumerates 262,144 bond configurations and iterates selected observables. The resulting ratios are relaxation-time lower bounds. No full transition matrix is diagonalized on that torus.

Partition coefficients use integer arithmetic. The variance budget includes rational checks. Spectra, matrix inequalities and probability comparisons use floating-point tolerances. The all-size argument is analytic and does not depend on the computations.

## Lean 4 companion archive (partial formalization)

Version `1.0.1` adds the Stage-1 Lean 4 companion archive `swendsen-wang-4color-lean4-v101.tar.gz`, verified across four independent kernel gates without custom axioms (153 audited root declarations; see `SCOPE.md` inside the archive for the exact boundary between formalized and analytic results).
