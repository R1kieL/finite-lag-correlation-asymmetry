# Cycle affinities bound correlation asymmetry at every time lag

This research note proves the finite-time conjecture in Eq. (S38) of the Supplemental Material to Ohga, Ito, and Kolchinsky. In a stationary finite-state Markov jump process, the microscopic cycle-affinity bound on normalized correlation asymmetry holds at every positive lag. A covariance-matrix estimate uses several observables at one lag. On a five-state ring, two sinusoidal probes give a lower bound of 3.43344 for a microscopic affinity of 3.46574.

The note also gives an exact five-state counterexample to a size-independent bound on the affinity of an arbitrary sampled cycle. A rational certificate and a family of odd rings explain the role of winding.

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
python -c "from pathlib import Path; Path('output/pdf').mkdir(parents=True, exist_ok=True)"
tectonic --outdir output/pdf paper/finite_lag.tex
~~~

Compiling with the supplied figure requires only Tectonic and its standard TeX resources. The script checks the bounds over all observable pairs by singular-value optimization on 48 heterogeneous generators at 11 lags each. It also evaluates eight quadratures of the semigroup identity and tests a reversible chain, a defective generator, a mixture of observation lags, and changes of probe basis. It compares the five-state propagator against its positive Poisson series. The lower bound on the chord probability ratio at lag 0.1 is verified with exact rational arithmetic.

## Sources and scope

The microscopic short-time bound is due to Ohga, Ito, and Kolchinsky. The transfer step has a precedent in the theory of sectorial contraction semigroups. The note gives the direct finite-state proof and identifies the measurable normalization at finite lag. All numerical results are population calculations. [Original conjecture, Eq. (S38)](https://arxiv.org/pdf/2303.13116#page=12) · [Semigroup theorem](https://doi.org/10.1016/j.jmaa.2010.01.036) · [Finite-time correlation bounds of Van Vu, Vo, and Saito](https://doi.org/10.1103/PhysRevResearch.6.013273)

The five-state construction concerns unrestricted sampled cycles and an explicit current-aligned decomposition. A four-state network inequality discussed by Bauer, Seifert, and van der Meer has a narrower domain. [Liang and Pigolotti, Eq. (23)](https://doi.org/10.1103/PhysRevE.108.L062101) · [Bauer, Seifert, and van der Meer, Sec. 4.2](https://arxiv.org/html/2412.15642v2#S4.SS2)

This unsigned working manuscript and its verification code were developed with AI assistance.

## License

The manuscript, its LaTeX source, original figures, and documentation are licensed under CC BY 4.0, with attribution to R1kieL. The Python verification and figure-generation code is licensed under the MIT License. [Full license terms](LICENSE)
