# Does the static contribution first beat sound at d = 46?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST), equal proposers (50% each, including supervision and computing resources). 26 December 2026.

[Question and partial proof](proof.pdf) · [Text](proof.md) · [Numerical table](results.csv) · [Selected checks](trace.jsonl)

The model and the decomposition into two rates are due to Julio Virrueta. The exact sign pattern for integer boundary dimensions d ≥ 4 is our question. Our partial result for review is that in this prescription the static-to-sound ratio is 1 + (2 log 2 − 1)/d + O(d⁻³ᐟ²). This establishes eventual dominance without locating the transition. The crossing in the figure is a numerical prediction.

![Estimated static contribution minus sound](gap.png)

## Scope and sources

* [Virrueta, The sound of Rényi growth](https://arxiv.org/pdf/2612.31489v1), 18 December 2026. See (2.13), (3.2), (3.14), (4.9), (4.12)–(4.14), (5.1), Table 1, Section 9.2 and Appendix F.2. The paper suggests a large-d expansion for the static response. Its numbers for d = 3 through 10 have the opposite ordering to our eventual result. We take the horizon prescription as part of the problem, and exclude d = 3 because of its different boundary condition.
* [He, Loganayagam, Rangamani, Sivakumar and Virrueta](https://arxiv.org/pdf/2202.04079v2), (3.7)–(3.9), [JHEP 09 (2022) 092](https://doi.org/10.1007/JHEP09(2022)092): the scalar master field and momentum-dependent radial coefficient. See also [Kodama and Ishibashi](https://arxiv.org/abs/hep-th/0305147) for the earlier gravitational perturbation framework.

We checked arXiv papers and versions, related metadata through Crossref and DataCite and the Physics Commons catalogs and issue history. Search terms included the preprint number, Virrueta, holographic capacity of entanglement, quench, sound, Rényi growth, membrane velocity, zero frequency and large dimension. PC-90143 concerns an entropy comparison across a conformal interface. We did not find this threshold or a proof deciding it. This is a limited search: the originating preprint is recent, and terminology, indexing delays and failed requests can hide other work.

## Review map

1. Check the source-free condition, logarithm, factor of d and the extra regular square in (4). With x = r⁻ᵈ the compact exterior is 0 < x < 1. The interior endpoint is X = 1 + 1/λ, not the horizon.
2. Sections 3–5 prove that the required normalization exists, with bounds away from the joint origin in momentum and reciprocal dimension. The high-frequency proof only needs an integrable bound.
3. Sections 6–9 estimate the change in flux ratio through the layer near x = 0 and obtain a uniform integrable error after subtraction. The logarithmic terms in Section 8 are matched coefficient by coefficient at **fixed** x. Section 10 integrates the subtraction explicitly.
4. To settle the sign pattern, give an all-d proof, or track explicit constants to an effective cutoff and validate the remaining finite cases. For a counterexample, certify one reversed or equal comparison. To prove a positive gap a rigorous lower integral can discard a positive tail; to prove a negative gap one needs an upper tail estimate too. None of the numerical scripts is an interval or proof checker.

## Reproduce

Tested with g++ (C++17), Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, SymPy 1.14.0, Matplotlib 3.11.2. Run from this folder with Python assertions enabled. The complete scan and the separate radial check may each take a few minutes.

```sh
g++ -O3 -std=c++17 -fPIC -shared static.cpp -o static.so
python algebra.py
python compare.py
python spectrum.py > repeat.csv
python radial.py
python plot.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

The plot uses the included results.csv. The last command requires TeX Live including newtx and Source Sans Pro.

* [algebra.py](algebra.py) tests exact cancellations including (9), the horizon finite part and three integrals. It does not verify the analytic estimates.
* [static.cpp](static.cpp) with [spectrum.py](spectrum.py) propagates (F − PZ′/Z)/w in log x and matches the regular and logarithmic horizon solutions. The starting ratio is taken from a local equilibrium approximation far out in log x. The integration uses fixed-step fourth-order Runge–Kutta with momentum-dependent step counts. The table uses order 26 Gauss–Legendre quadrature per panel and rates 48 below d = 500, 128 above or at 500. Columns give d, the sound term, the static integral to u = 32, its extrapolation, the estimated difference, d times the relative difference and the estimated fraction of the static integral coming from the regular square.
* [radial.py](radial.py) independently integrates the linear field and radial flux of (3) in log |d log r| by adaptive DOP853, periodically rescaling amplitudes. It uses the original area coefficients. An earlier implementation missed r⁻² in the transformed flux derivative, which caused obvious disagreement. The corrected code gives gaps −0.01291216, +0.00232326 at d = 45, 46; the first scheme gives −0.01291166, +0.00232379. At d = 4 and 10 both estimates of the static term are within 0.000001 of the corresponding entries of Table 1 of the preprint.
* [compare.py](compare.py) compares the two integrands at five momenta and four dimensions. In this run the largest relative discrepancy was below 0.000004. Omitting the regular square made the worst discrepancy larger than 0.97.
* For the extrapolation both methods add one third of the integral from u = 16 to 32, as would be exact for a pure inverse cube beyond 16. The second program also prints the results at earlier cutoffs. This leading-power treatment is simpler than the fit of Appendix F.2. An early scan varied the radial resolution together with the cutoff, which obscured the tiny positive tail at d = 10000. The final table integrates the additional panel separately at the same resolution. No rigorous numerical error or tail enclosure is claimed. The extra digits in the table are supplied for comparison of implementations only.

OpenAI Codex (gpt-6.3-astra xhigh) assisted in research, analysis, writing, programming and checking. The trace consists of selected technical outputs, including preliminary diagnostics; it is not a full transcript. Short extracts from PDF text are attributed to the sources identified above and may lose mathematical formatting. Original text, figure and data: CC BY 4.0. Code: Apache-2.0.
