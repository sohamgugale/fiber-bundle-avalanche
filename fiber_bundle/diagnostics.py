"""Statistical diagnostics using independent, fixed-load forced-root trials."""
import numpy as np
from scipy.stats import poisson, chi2
from .model import reconstruct_tree


def poisson_gof(counts, mu, expected_min=5):
    """Fixed-mean Pearson GOF; pool all upper-tail categories with small counts.

    Assumes independent trials and pre-specified mu. Not applied to pooled
    descendants (which have within-avalanche dependence and selection effects).
    """
    counts = np.asarray(counts, int)
    n = len(counts)
    cut = 0
    while n * poisson.sf(cut, mu) >= expected_min and n * poisson.pmf(cut, mu) >= expected_min:
        cut += 1
    if cut < 1:
        return np.nan, np.nan, 0
    observed = np.bincount(np.minimum(counts, cut), minlength=cut+1)
    expected = n * np.r_[poisson.pmf(np.arange(cut), mu), poisson.sf(cut-1, mu)]
    if np.any(expected < expected_min):
        return np.nan, np.nan, 0
    statistic = float(np.sum((observed-expected)**2/expected))
    return statistic, float(chi2.sf(statistic, cut)), cut


def correlation_ci(pairs, rng, bootstrap=1000):
    """One sibling pair per independent trial; bootstrap whole pairs."""
    a = np.asarray(pairs, float)
    if len(a) < 8 or np.any(np.std(a, axis=0) == 0):
        return np.nan, np.nan, np.nan
    def corr(x):
        if np.any(np.std(x, axis=0) == 0):
            return np.nan
        return np.corrcoef(x.T)[0, 1]
    estimate = corr(a)
    values = [corr(a[rng.integers(0, len(a), len(a))]) for _ in range(bootstrap)]
    lo, hi = np.nanpercentile(values, [2.5, 97.5])
    return float(estimate), float(lo), float(hi)


def forced_root_trials(law, x, n, trials, rng, bootstrap_rng):
    """Exactly one root at load x; independent survivor strengths conditioned >x.

    Unlike quasi-static sampling, every trial is observed at the same load and
    intact count. No descendant is selected based on final avalanche size.
    Raw sibling pairs are first two children of roots with >=2 children, at
    most one pair per trial. Conditional residuals remove predicted state drift.
    """
    root_counts, sizes, nonterminal_drifts, raw_pairs, residual_pairs = [], [], [], [], []
    terminal = 0
    for _ in range(trials):
        t = np.r_[x, np.sort(law.conditional_sample(rng, x, n-1))]
        tree = reconstruct_tree(t, presorted=True)
        root = tree.nodes[0]
        root_counts.append(len(root.children))
        sizes.append(tree.size)
        terminal += int(tree.terminal)
        if not tree.terminal:
            # Drift in the *continuum approximation* across processed parents.
            final_mu = float(law.mu(tree.nodes[-1].load_before))
            if np.isfinite(final_mu):
                nonterminal_drifts.append(final_mu-float(law.mu(x)))
        if len(root.children) >= 2:
            a, b = tree.nodes[1:3]  # BFS, so first two root children
            raw_pairs.append([len(a.children), len(b.children)])
            residuals = []
            for node in (a, b):
                p = law.conditional_failure_probability(node.load_before, node.load_after)
                m = node.undiscovered_before
                residuals.append(len(node.children) - m*p)
            residual_pairs.append(residuals)
    y = np.array(root_counts)
    mu = float(law.mu(x))
    stat, pval, df = poisson_gof(y, mu)
    raw = correlation_ci(raw_pairs, bootstrap_rng)
    residual = correlation_ci(residual_pairs, bootstrap_rng)
    p = law.conditional_failure_probability(x, x*n/(n-1))
    out = dict(load=x, intact=n, trials=trials, mu_poisson=mu,
               exact_root_binomial_mean=(n-1)*p, root_mean=float(y.mean()),
               root_variance=float(y.var(ddof=1)), root_mean_se=float(y.std(ddof=1)/np.sqrt(trials)),
               pearson_chi2=stat, pearson_df=df, pearson_p=pval,
               mean_total_size=float(np.mean(sizes)), terminal_fraction=terminal/trials,
               nonterminal_mu_drift_n=len(nonterminal_drifts),
               nonterminal_mu_drift_mean=float(np.mean(nonterminal_drifts)) if nonterminal_drifts else np.nan,
               nonterminal_mu_drift_p95=float(np.percentile(nonterminal_drifts,95)) if nonterminal_drifts else np.nan,
               sibling_pairs=len(raw_pairs), sibling_r=raw[0], sibling_r_lo=raw[1], sibling_r_hi=raw[2],
               residual_r=residual[0], residual_r_lo=residual[1], residual_r_hi=residual[2])
    return out, y
