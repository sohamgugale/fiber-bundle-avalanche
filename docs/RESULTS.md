# Results — full profile

All values below were produced by the included numerical implementation, using the committed CSV outputs. The original report's data were used only to check the recreated Version 1. No original source code was provided. The plot filenames are relative to repository root.

## V1 — reproducing the report

100 uniform bundles × 100,000 fibers, seed 42. Mean maximum normalized stress **0.2500075268**, theoretical 0.25 (relative difference 0.00301%). Across-bundle SD 0.0007463643, SE 0.0000746364; 95% mean CI [0.2498594, 0.2501556]. The tiny mean error is well within sampling uncertainty and must not be interpreted as guaranteed simulation accuracy. First bundle critical stress 0.251332371, terminal avalanche begins at x=0.4922776829 and contains 51,055 failures. All match the published values at their stated precision.

| Starting load interval | Empirical mean | Branching prediction | Relative error |
|---|---:|---:|---:|
| [0.09, 0.10) | 1.118 | 1.117 | +0.05% |
| [0.29, 0.30) | 1.725 | 1.720 | +0.31% |
| [0.39, 0.40) | 2.906 | 2.881 | +0.85% |
| [0.44, 0.45) | 5.098 | 5.051 | +0.92% |
| [0.48, 0.49) | 17.572 | 17.198 | +2.17% |

Nonterminal avalanches only. The relative errors use unrounded values. At the near-critical bin the whole-bundle bootstrap 95% interval is approximately [−7.08%, +13.49%], cautioning against overinterpreting the 2.17% point error. The separate 20,000-trial Poisson extinction calculations also reproduce the report to its stated precision: empirical q 0.8534, 0.6601, 0.41525, 0.2473 at x=0.52,0.55,0.60,0.65, respectively. No unresolved trajectories; cutoff at population 1,000 is an approximation.

![Baseline](../results/figures/01_baseline.png)

## V2.1 — parents and generation invariance

In 60 bundles of 2,000 fibers, **8,007 multi-fiber avalanches** were checked under both ascending and descending sibling orders; **all** reconstructed sizes and generation counts matched the independent simultaneous-wave mechanics and the exact record sizes. Of those trees, **1,408** had different parent maps when sibling order was changed, and **2,191** had at least one parent with multiple children in ascending order. This is positive evidence that the overall physical outcome is invariant while individual parenthood is not. It is not a causal identification or an exhaustive proof by experiment.

![Parent example](../results/figures/02_parent_assignment.png)

## V2.2 — statistical assumptions

5,000 forced-root trials per x, 2,000 initially intact fibers.

| x | Theoretical μ | Observed root mean | Root variance | Raw Poisson GOF p | Sibling pairs | Sibling r (95% bootstrap CI) |
|---:|---:|---:|---:|---:|---:|---|
| 0.20 | 0.2500 | 0.2668 | 0.2561 | 0.0208 | 133 | −0.078 [−0.197, 0.077] |
| 0.40 | 0.6667 | 0.6522 | 0.6670 | 0.5146 | 694 | +0.033 [−0.039, 0.102] |
| 0.48 | 0.9231 | 0.9456 | 0.9616 | 0.4361 | 1,230 | −0.054 [−0.106, 0.003] |

The first raw p-value is less than 0.05; with three comparisons even it does not reject using Bonferroni's 0.05/3 threshold. Counts follow a binomial law exactly in this conditional design, and the Poisson approximation is close in the sampled marginal distribution. Do not claim the data prove a Poisson process. All raw and residual sibling intervals include zero, indicating that these diagnostics did not detect clear linear dependence; they do not rule out other dependence. Sample pairs are conditioned on roots having at least two children, one pair per independent trial. Offspring means change with evolving state.

| x | Mean total size, all trials | Terminal fraction | Mean μ drift (nonterminal) | 95th-percentile μ drift (nonterminal) |
|---:|---:|---:|---:|---:|
| 0.20 | 1.3544 | 0% observed | 0.000055 | 0.000313 |
| 0.40 | 2.993 | 0% observed | 0.001118 | 0.005038 |
| 0.48 | 66.264 | 2.92% | 0.006641 | 0.033098 |

At x=0.48, idealized mean size is 13 for a fixed μ≈0.9231. The actual forced-root finite model recorded mean size 66.264 including complete collapses. This is not a contradiction: a finite bundle can cross into an unstable regime at fixed applied force, as load per survivor increases, invalidating a constant-μ idealization. The near-critical result is for the given forced-root design and N_remaining, not a universal collapse risk.

![Distribution and pair correlations](../results/figures/03_offspring_validation.png)
![Mean drift and complete collapse](../results/figures/04_mean_drift.png)

## V2.3 — finite-size scaling

100 independent bundles per size.

| N | Mean critical stress | SD across bundles | Signed relative bias | Avalanche-size error at [0.48,0.49) |
|---:|---:|---:|---:|---:|
| 100 | 0.260798 | 0.025269 | +4.319% | −82.85% |
| 1,000 | 0.252425 | 0.008774 | +0.970% | −62.45% |
| 10,000 | 0.250644 | 0.002448 | +0.258% | −22.28% |
| 100,000 | 0.250098 | 0.000806 | +0.039% | −7.29% |
| 1,000,000 | 0.250042 | 0.000291 | +0.017% | +2.77% |

The standard deviation is roughly 87 times smaller at one million fibers than at 100 fibers; empirical log-log SD slope −0.491. This is a descriptive fit, not a discovery of a universal exponent. Near-critical nonterminal mean-size errors are much more pronounced in smaller bundles, in part because final collapses are excluded and sample critical loads vary. At N=1,000,000 the [0.48,0.49) 95% cluster bootstrap error interval is [−0.93%, +6.50%]. At [0.39,0.40), the error is +0.36% for N=1,000,000. Error need not decrease monotonically for every sample. See `scaling_avalanche_bins.csv` for all bins and sample counts.

![Scaling](../results/figures/05_finite_size_scaling.png)

## V2.4 — generalization

60 independently simulated bundles × 100,000 fibers per case.

| Strength distribution | Analytical x_c | Analytical σ_c | Simulated mean σ_c | Signed relative bias |
|---|---:|---:|---:|---:|
| Uniform | 0.500000 | 0.250000 | 0.250155 | +0.0620% |
| Weibull k=1.5, λ=1 | 0.763143 | 0.391811 | 0.391898 | +0.0222% |
| Weibull k=2, λ=1 | 0.707107 | 0.428882 | 0.429295 | +0.0963% |
| Weibull k=5, λ=1 | 0.724780 | 0.593399 | 0.593370 | −0.0050% |
| Weibull k=2, λ=1.5 | 1.060660 | 0.643323 | 0.643494 | +0.0266% |

All ensemble mean capacities are within 0.1% of the theoretical prediction for the tested configurations. For Weibull k=2, λ=1, the 95% interval for the mean is approximately +0.02% to +0.17% and excludes zero; the other four intervals include it. A small positive bias is consistent with the finite-size effect in V2.3, but one interval out of five does not establish it. For nonterminal avalanches at [0.78,0.80)x_c, point relative errors are all below 0.6% in magnitude; in the [0.94,0.96)x_c bin errors range from −0.36% to +8.71%. This again highlights the near-critical limitation and uncertainty of the branching approximation. Uniform and Weibull parameters are hypothetical, without experimental calibration.

![Generalized strength laws](../results/figures/06_generalized_distributions.png)

## Reproducibility and validation

Run `python -m unittest discover -s tests -v` (eight tests), then `python -m fiber_bundle --profile full --out results-recomputed`. The committed full results are prior verified execution outputs. The notebook includes a walkthrough of the same source functions. The GitHub Actions workflow runs the unit tests and the quick profile.
