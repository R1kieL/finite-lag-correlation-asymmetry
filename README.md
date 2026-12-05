# Cycle affinities bound correlation asymmetry at every time lag

This research note proves the finite-time conjecture in Eq. (S38) of the Supplemental Material to Ohga, Ito, and Kolchinsky. In a stationary finite-state Markov jump process, the microscopic cycle-affinity bound on normalized correlation asymmetry holds at every positive lag with nonzero autocorrelation decrements. On a five-state ring with known topology, two sinusoidal probes give a lower bound of 3.02678 using the increment covariance. The residual covariance of a linear prediction from those same probes raises the bound to 3.43344. The microscopic affinity is 3.46574.

On a five-state ring, an exact counterexample shows that an unrestricted sampled cycle can exceed the sum of the absolute microscopic affinities. At lag 0.1 the star cycle has affinity 5.79270. A second admissible current decomposition uses cycles of affinity 3.00959 and 3.46253, both below the microscopic value of 3.46574. On larger odd rings the amplification of a sampled cycle can grow arbitrarily large at fixed microscopic affinity.

## Files

- [Research note (PDF)](output/pdf/finite_lag.pdf)
- [LaTeX source](paper/finite_lag.tex)
- [Vector figure](figures/ring_observables.pdf)
- [Verification and figure script](verify.py)
- [Pinned Python dependencies](requirements.txt)

## Reproduction

Run the following from the project root with Python 3.12 in a fresh virtual environment. The script prints its checks and regenerates the vector figure. Tectonic compiles the manuscript from the supplied source and figure.

~~~text
python -m pip install -r requirements.txt
python verify.py --figure figures/ring_observables.pdf
tectonic --outdir output/pdf paper/finite_lag.tex
~~~

The checkout includes the output/pdf directory. For a build from sources alone, create that directory before running Tectonic. Compiling with the supplied figure requires only Tectonic and its standard TeX resources. The script checks the bounds over all observable pairs by singular-value optimization on 48 heterogeneous generators at 11 lags each. It also checks eight quadratures of the semigroup identity, detailed balance, vanishing increments on closed classes, a defective generator, mixed lags, and changes of probe basis. At lag 0.1, exact rational bounds on the five-state propagator certify the star-cycle violation and a second current decomposition whose cycles are all below the microscopic affinity.

## Sources and scope

The microscopic short-time bound is due to Ohga, Ito, and Kolchinsky. The transfer step has a precedent in the theory of sectorial contraction semigroups. The note gives the direct finite-state proof and identifies the measurable normalization at finite lag. All numerical results are population calculations. [Original conjecture, Eq. (S38)](https://arxiv.org/pdf/2303.13116#page=12) · [Semigroup theorem](https://doi.org/10.1016/j.jmaa.2010.01.036) · [Finite-time correlation bounds of Van Vu, Vo, and Saito](https://doi.org/10.1103/PhysRevResearch.6.013273)

The five-state construction concerns unrestricted sampled cycles and an explicit current-aligned decomposition. The four-state network inequality studied by Bauer, Seifert, and van der Meer has a narrower domain. [Liang and Pigolotti, Eq. (23)](https://doi.org/10.1103/PhysRevE.108.L062101) · [Bauer, Seifert, and van der Meer, journal article](https://doi.org/10.1088/1751-8121/adbc52) · [Open text, Sec. 4.2](https://arxiv.org/html/2412.15642v2#S4.SS2)

This unsigned working manuscript and its verification code were developed with AI assistance.

## Citation and automated verification

[![Reproduce paper](https://github.com/R1kieL/finite-lag-correlation-asymmetry/actions/workflows/reproduce.yml/badge.svg?branch=main)](https://github.com/R1kieL/finite-lag-correlation-asymmetry/actions/workflows/reproduce.yml?query=branch%3Amain)

**Manuscript.** *Cycle affinities bound correlation asymmetry at every time lag* (2026). AI-assisted working manuscript, v0.2. The manuscript has no author byline. [Versioned PDF](https://github.com/R1kieL/finite-lag-correlation-asymmetry/blob/v0.2/output/pdf/finite_lag.pdf) · [Manuscript BibTeX](CITATION.bib)

**Code.** GitHub’s **Cite this repository** exports the citation for the v0.2 verification code, credited to R1kieL. [Machine-readable citation](CITATION.cff)

On pushes to `main` and on pull requests, Actions runs the numerical checks, regenerates the vector figure, and compiles the paper from source. It compares the extracted text and every page rendered at 96 dpi with the committed PDF. A successful run provides the rebuilt manuscript, its SHA-256 checksum and the build environment for 30 days. The versioned PDF above remains available independently of these runs.

## License

The manuscript, its LaTeX source, original figures, and documentation are licensed under CC BY 4.0, with attribution to R1kieL. The Python verification and figure-generation code is licensed under the MIT License. [Full license terms](LICENSE)
