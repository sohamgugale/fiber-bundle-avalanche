# Cascading Failure in Fiber Bundles

**Equal-load-sharing mechanics · Galton–Watson branching approximation · Monte Carlo simulation · finite-size scaling**

Research portfolio project by Soham Gugale, extending the December 2026 Applied Stochastic Processes course report at Duke University. The model simulates cascading fiber failures under a fixed external force and compares them with predictions from probability theory. It is a stylized model, not a calibrated material-design tool.

![Mechanical capacity and avalanche validation](results/figures/01_baseline.png)

## What this project investigates

1. **Version 1:** Reproduce the original uniform-strength fiber-bundle simulation and compare the continuum critical stress, subcritical mean avalanche size, and idealized branching extinction probability with theory.
2. **Version 2.1:** Reconstruct a unique bookkeeping parent for each failure using a breadth-first sequential redistribution rule; verify that changing sibling order does not alter the physical avalanche size or simultaneous generation sizes.
3. **Version 2.2:** Test Poisson offspring counts, sibling dependence and mean drift using independently sampled fixed-load trials. Include both uncertainty and evidence of approximation limitations.
4. **Version 2.3:** Measure capacity convergence and avalanche prediction error across five original bundle sizes (100 to 1 million fibers), with 100 independent bundles per size.
5. **Version 2.4:** Generalize the model to arbitrary continuous strength distributions in theory and implement uniform and Weibull laws in code; evaluate four Weibull parameter sets.

C++/OpenMP and local load sharing are deliberately out of scope. The implementation is Python + NumPy, SciPy, pandas and Matplotlib.

## Key verified simulation results

| Experiment | Reproduced or measured result |
|---|---|
| Original baseline (100 × 100,000) | Mean critical stress **0.25000753** vs theoretical 0.25; all five published avalanche-size rows reproduced to their reported precision. |
| Tree reconstruction | **8,007** multi-fiber avalanches verified against the record algorithm and direct simultaneous waves under both sibling orders; 1,408 had different parent maps. |
| Root offspring at x=0.40 | Empirical mean **0.6522** vs theoretical 0.6667 across 5,000 independent trials (2,000 intact fibers); raw Poisson GOF p=0.515. |
| Near-critical forced roots (x=0.48) | **2.92%** of trials collapsed the entire remaining 2,000-fiber bundle; the constant-mean model misses these large events. |
| Finite-size scaling | Across-bundle critical-stress SD decreased from 0.02527 (N=100) to 0.0002912 (N=1,000,000); fitted log-log slope −0.491, descriptive only. |
| Weibull capacity validation | Mean critical stresses within **0.1%** of continuum maxima across the five distribution/parameter cases (60 × 100,000 each). |

The raw Poisson goodness-of-fit p-value at x=0.20 was 0.0208; the other two were 0.515 and 0.436. A Bonferroni correction for the three diagnostics makes none significant at familywise 5%, but non-rejection does not prove a Poisson law. All three raw sibling correlation bootstrap intervals included zero; this does not prove independence. See [results and interpretation](docs/RESULTS.md) for the full qualifications.

![Parent reassignment with fixed wave sizes](results/figures/02_parent_assignment.png)

![Finite-size scaling](results/figures/05_finite_size_scaling.png)

## Quick start

Clone or extract the repository, then run from its root. Python 3.12 was used to generate the committed results.

```bash
python -m venv .venv
# macOS / Linux:
source .venv/bin/activate
# Windows (PowerShell): .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m fiber_bundle --profile quick --out results-quick
python -m fiber_bundle --profile full --out results-recomputed
```

`quick` is a reduced smoke experiment, not suitable for scientific conclusions. `full` reproduces the committed analysis using fixed seeds; run time depends on hardware. The repeated sorted arrays are handled one bundle at a time: no requirement for 100 million fibers to fit in memory. Results are CSV and PNG files. Recompute to a separate output directory to preserve the shipped files. `results/run_metadata.json` records the environment and seeds. Exact floats can vary slightly by environment.

### Notebook

```bash
python -m pip install -r requirements-notebook.txt
jupyter lab
```

Open **`fiber_bundle_avalanche.ipynb`**. It contains a guided Version 1 + Version 2 narrative, executable demonstrations, all numerical tables and figures. It loads the bundled full results by default; set `RECOMPUTE = True` in the setup cell to rerun the full pipeline into `results-recomputed`. Keep the notebook with its source modules and data files.

### Project structure

```text
fiber-bundle-avalanche/
├── README.md
├── fiber_bundle_avalanche.ipynb   # Complete interactive analysis
├── fiber_bundle/
│   ├── model.py                   # Sorted record algorithm and queue-based trees
│   ├── theory.py                  # Strength distributions, capacity, extinction
│   ├── diagnostics.py             # Offspring GOF and clustered correlation analysis
│   ├── experiments.py             # All experiments, tables and plots
│   └── __main__.py                # Command-line entry point
├── tests/test_model.py            # Eight deterministic automated tests
├── results/                       # Full-profile CSVs, figures and run metadata
├── docs/
│   ├── METHODS.md                 # Mathematical derivations and experimental design
│   └── RESULTS.md                 # Measured findings, qualifications and interpretation
├── requirements.txt
├── requirements-notebook.txt
├── LICENSE
└── .github/workflows/ci.yml        # GitHub Actions smoke check
```

## Mathematical model

Let `N` be the original number of fibers, `n` the still-intact count, `F` the applied force, `x = F/n` the per-survivor load, and `σ = F/N` the normalized stress. If independent breaking strengths follow CDF `H` and density `h`, then in the large-system limit

- Capacity: `σ(x) = x[1 − H(x)]`.
- Approximate reproduction mean: `μ(x) = x h(x) / [1 − H(x)]`.
- At an interior capacity maximum: `μ(x_c) = 1`.
- Ideal Poisson branching extinction: smallest solution of `q = exp(μ(q−1))`; for `μ < 1`, mean avalanche size `1/(1−μ)` including the root.

Uniform `[0,1]` strengths give `x_c=0.5`, `σ_c=0.25`. Weibull shape `k` and scale `λ` give `μ=k(x/λ)^k`, `x_c=λ k^(−1/k)`, and `σ_c=x_c exp(−1/k)`. These branching expressions describe a limiting approximation; finite ELS failures are not exactly independent, identically distributed offspring.

### Algorithm

Sort the strengths `T_(i)` and compute the force thresholds `F_i = (N−i+1)T_(i)` (1-indexed). New strict records begin avalanches; the intervening ranks fail at the previous record force. Sorting is O(N log N) and the record scan is O(N). A threshold-crossing queue then assigns children during each fixed-force avalanche. The assignment is non-unique across sibling orders: **it represents bookkeeping, not a unique physical cause**.

## Limits and integrity

- Equal load sharing ignores location, matrix geometry and stress concentrations. The model is not validated against experimental fiber-strength measurements.
- Finite bundle failure is bounded and terminal collapse is not an infinite branching process. The idealized extinction simulation is separate.
- Quasi-static mean-size bins omit the terminal avalanche, as in the original paper. This selection can particularly affect small or near-critical bundles.
- Fixed-load root trials condition on a prescribed initial state, rather than select physical avalanche roots after the fact. Sibling intervals are descriptive; zero correlation is weaker than independence. Details are in [METHODS.md](docs/METHODS.md).
- Version 1 is a fresh implementation reconstructed from the original report and matches the published baseline at its stated precision; the original source code was not supplied. Version 2 is an assisted extension. No external code or experimental data were used.

## License

Released under the [MIT License](LICENSE).

## References

- Gugale, S. (December 2026). *Avalanche Failure in Fiber Composites as a Branching Process*. Duke University course report, Applied Stochastic Processes. (Original report not bundled for public distribution.)
- Pradhan, S., Hansen, A., & Chakrabarti, B. K. (2010). Failure processes in elastic fiber bundles. *Reviews of Modern Physics*, 82, 499–555. [Preprint](https://arxiv.org/abs/0808.1375).
- Hemmer, P. C., & Hansen, A. (1992). The distribution of simultaneous fiber failures in fiber bundles. *Journal of Applied Mechanics*, 59, 909–914. [DOI](https://doi.org/10.1115/1.2894060).
