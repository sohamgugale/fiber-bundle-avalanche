# Mathematical and computational methods

## Notation and mechanics

Let `N` denote the initial number of fibers, `n` the number remaining intact, `F` the total force, `x=F/n` the force on each intact fiber, and `σ=F/N` the normalized force per original fiber. Strengths are independently sampled, failures are irreversible, and all surviving fibers share the force equally. The force grows quasi-statically between avalanches and is fixed within an avalanche. A fiber fails when its strength is at or below the load. These are normalized model units, not a calibration to an actual material.

For a continuous CDF `H`, density `h`, and survival `S=1−H`, the large-bundle survivor fraction approaches `S(x)`, so `σ(x)=x S(x)`. Differentiate to get `dσ/dx=S(x)−x h(x)=S(x)[1−μ(x)]`, with `μ(x)=x h(x)/S(x)`. Where the derivative changes sign from positive to negative and `S>0`, this gives a capacity maximum at `μ=1`. Not every possible distribution has a unique interior maximum; uniform and Weibull do.

### Exact finite mechanical simulation

Sort thresholds in ascending order: `T_(1), …, T_(N)`. When ranks 1 through i−1 have failed, `F_i=T_(i)(N−i+1)` is the force needed to break rank i. A new avalanche begins whenever `F_i` is strictly greater than every earlier threshold force. Every subsequent rank with `F_j≤F_i` fails without raising the external force, until the next record. Exact equality remains in the current avalanche. The final avalanche starts at the maximum threshold force and ends when no survivor remains. The finite critical stress is `max_i F_i/N`. Sorting dominates runtime, O(N log N); threshold construction and scanning take O(N) time and memory.

## Version 1: uniform strengths and branching theory

For `H(x)=x` on `[0,1]`, `σ=x(1−x)` and `μ=x/(1−x)`; hence `x_c=0.5` and `σ_c=0.25`. If one root fails at load x with n intact, the force is nx; after removal the load is `x'=nx/(n−1)`. The surviving strengths conditioned on `T>x` have conditional failure probability

`p = [H(x')−H(x)]/[1−H(x)]`.

For a forced root, the exact finite offspring law is `Binomial(n−1,p)` under the independent conditional survivor model. If x'≤1 and strengths are uniform, `(n−1)p = x/(1−x)` exactly. With smooth h and large n, `x'−x = x/(n−1)` is tiny, and the expected count tends to `μ(x)=x h(x)/[1−H(x)]`. The Poisson approximation follows from many small-probability opportunities. Subsequent offspring need not be IID because the finite state evolves.

For a Galton–Watson process with Poisson(μ) offspring, `G(s)=exp[μ(s−1)]`. The extinction theorem gives q as the smallest fixed point `G(q)=q`. Critical/subcritical processes die almost surely; q<1 for μ>1. For μ<1 the expected total number of individuals, including the root, is the geometric sum `1/(1−μ)`. At μ=1 extinction is almost sure but the idealized expected total size diverges. A physical finite bundle always has bounded avalanche size.

Baseline configuration: 100 independent uniform bundles of N=100,000, seed 42, bin width 0.01. Exclude terminal collapse, bin roots by x in [0,0.49), and average the theoretical prediction at the *observed* starting loads. This reproduces the original course report. The separate extinction experiment uses 20,000 Poisson branching processes per supercritical x, seed 2026, population cutoff ≥1,000 or 500 generations. Cutoff classification estimates ideal non-extinction; the chance of later extinction after reaching 1,000 is at most q^1000. Unresolved cases are reported rather than silently classified. The `cutoff_extinction_fraction` and `cutoff_extinction_plus_unresolved_fraction` bracket the cutoff-classification ambiguity only, not the true probability including potential post-cutoff extinction.

## Version 2.1: parent–child reconstruction

Multiple failures can collectively overload another fiber, so it is not possible to identify a unique physical cause under equal load sharing. Define a deterministic *accounting rule* instead:

1. Begin with the root in a FIFO queue; set the external force to the triggering threshold.
2. Process one queued failure. Its removal increments load from `F/n` to `F/(n−1)`.
3. Discover all previously undiscovered strength ranks crossed by the new load. Assign these children to the removed fiber and enqueue them at generation `parent_generation+1`.
4. Continue until the queue is empty. Within each generation, reverse sibling processing order as an alternative convention.

Queued-but-already-overloaded fibers remain in the bookkeeping denominator until their removal. Thus their combined load increments exactly reconstruct the simultaneous physical wave. All load intervals for new children are disjoint, and each nonroot has exactly one parent. The exact parent and offspring count may depend on ordering, but the wave sizes and total size do not. Exact ties at the triggering threshold use one designated root; for continuous strengths ties have probability zero.

Example: strengths 2, 2.3, 2.4, 4, 12; force 10. Removing A raises x from 2 to 2.5, discovering B and C; B's removal raises x to 3.333 and C's to 5, so D is assigned to C. Reversing the siblings assigns D to B. The wave counts are [1,2,1] either way. One fiber survives. The project tests both orders against an independent simultaneous-wave routine and every selected exact record avalanche. This validates invariance of the bookkeeping construction, not an exact Galton–Watson equivalence.

## Version 2.2: statistical validation, not assumption confirmation

Use 5,000 independent experiments per initial x in {0.20, 0.40, 0.48}; each has exactly 2,000 intact fibers, one designated root of strength x, and 1,999 directly sampled independent survivor strengths conditioned to exceed x. The design avoids pooling dependent offspring across arbitrary load states or selecting only a certain final avalanche size. Initial x is the actual early avalanche load, not normalized stress.

- **Root law:** Compare empirical frequencies to the fixed theoretical Poisson(μ) via Pearson chi-square with upper-tail pooling until every expected count is ≥5. The mean is specified before sampling, not fitted; report raw p-values for all three experiments, with Bonferroni as a simple optional multiplicity correction. Non-rejection is not proof. The exact finite root law in this design is binomial, not Poisson.
- **Sibling dependence:** For each trial whose root has at least two children, use the first two BFS children (one pair per independent trial). Compute Pearson correlations and percentile bootstrap intervals by resampling complete pairs (1,000 resamples). Root-child selection is conditional on at least two children and only this sibling position is studied; the diagnostic does not establish joint or universal independence.
- **State effects:** Given current load x, next load x', and m *undiscovered* fibers (not necessarily n−1), conditional expected new offspring is `m[H(x')−H(x)]/[1−H(x)]`. Subtract this state-specific conditional mean from each sibling count and report residual correlation as an additional diagnostic. The pending queue changes m. This is why the continuum `μ(x)` is not the exact finite descendant mean.
- **Mean drift:** For each nonterminal trial, evaluate continuum μ at the first and last pre-removal states, and record the mean and 95th percentile of their difference. Terminal collapses are reported separately to avoid evaluating the uniform hazard beyond its support. Report mean observed total size over ALL trials, including terminal, and keep these distinct from baseline nonterminal averages.

## Version 2.3: finite-size scaling

Use 100 independently sampled bundles per original N in {100,1,000,10,000,100,000,1,000,000}; RNG streams are separated by N with SeedSequence. Report mean, SD, SE, bias and two-sided 95% Student-t intervals for mean normalized critical stress. Fit a descriptive least-squares line in log(SD) vs log(N). Five system sizes and one set of seeds do not prove a universal scaling exponent.

For avalanche comparison, use fixed half-open bins [0.39,0.40) and [0.48,0.49), omitting final collapse as in the original work. Pool observed and theoretical sums across bundles, not equal-weight averages of nonempty bins; signed percent error is `100*(sum size/sum theoretical size−1)`. Bootstrap whole independent bundles (500 resamples), rather than individual correlated avalanches. These percentile intervals are approximate; for sparse bins they are noisy, and conditional nonterminal selection can introduce bias near criticality. No claim of monotonic sample error is made.

## Version 2.4: generalized strengths

The Weibull survival is `S(x)=exp[−(x/λ)^k]`, with positive shape k and scale λ. Its density is `h(x)=(k/λ)(x/λ)^(k−1) exp[−(x/λ)^k]`, yielding `μ(x)=k(x/λ)^k`. At the capacity maximum:

`x_c=λ k^(−1/k)`,  `σ_c=x_c exp(−1/k)`.

Use the same exact mechanical simulator with 60 bundles × 100,000 fibers per distribution. Uniform plus Weibull cases `(k,λ)=(1.5,1),(2,1),(5,1),(2,1.5)` use independent seed streams. Compare capacity and nonterminal mean avalanche sizes in relative x bins [0.78,0.80)x_c and [0.94,0.96)x_c. Relative bins are comparable relative to each law's critical load, but not necessarily at identical μ. Weibull parameters are illustrative and not fitted to material data. The derivation applies to continuous distributions with positive survival and suitable smoothness, whereas the code implements the two specified families only.

## Scope and next steps

Equal load sharing, distribution choice and branching approximation are modeling limitations. Local load sharing, experimental calibration, GPU/C++ and parallel computing are not part of this version. Future work could validate claims against measured material strengths or investigate spatial stress concentrations. No such results are claimed here.
