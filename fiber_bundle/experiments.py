"""Reproducible experiments and report-ready figures.

All force-controlled experiments use sampled strengths; the idealized Poisson
simulation is a separate experiment. Full profile mirrors the paper's baseline
and expands it. Quick profile is useful for CI / sanity checks.
"""
from pathlib import Path
import json
import platform
import sys
import numpy as np
import pandas as pd
import scipy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import poisson, t as student_t
from .model import simulate_bundle, reconstruct_tree, simultaneous_waves
from .theory import StrengthLaw, expected_size, extinction_probability
from .diagnostics import forced_root_trials

BASE_BINS = [(i/100, (i+1)/100) for i in range(0,49)]
FOCUS_BINS = [(0.09,.10),(.29,.30),(.39,.40),(.44,.45),(.48,.49)]
PAPER = [(.09, 1.118, 1.117),(.29,1.725,1.720),(.39,2.906,2.881),(.44,5.098,5.051),(.48,17.572,17.198)]
BLUE, ORANGE, GREEN = '#246b9c', '#e18c38', '#19866d'
plt.rcParams.update({'figure.dpi':130,'savefig.dpi':180,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.alpha':.18,'font.size':10,'figure.facecolor':'white'})


def savefig(fig, path):
    fig.tight_layout()
    fig.savefig(path, bbox_inches='tight')
    plt.close(fig)


def save_table(rows, path):
    frame = pd.DataFrame(rows)
    frame.to_csv(path, index=False, float_format='%.10g')
    return frame


def bins_for_bundle(bundle, law, bins):
    """Exclude terminal collapse, restrict to subcritical bins, preserve counts."""
    x, S = bundle.start_loads[:-1], bundle.sizes[:-1]
    # Roots are ascending in strength: searchsorted boundaries, half-open bins.
    mu = law.mu(x)
    th = expected_size(mu)
    out = []
    for lo, hi in bins:
        a, b = np.searchsorted(x, [lo, hi], side='left')
        out.append([b-a, np.sum(S[a:b]), np.sum(th[a:b])])
    return np.asarray(out, float)


def aggregate_bins(contributions, bins, rng, bootstrap=500):
    values = np.array(contributions)
    total = values.sum(axis=0)
    # Resample independent bundles, not correlated avalanches. Ratio of pooled sums.
    boot = values[rng.integers(0,len(values),(bootstrap,len(values)))].sum(axis=1)
    rows = []
    for i, (lo,hi) in enumerate(bins):
        k, sum_s, sum_th = total[i]
        if k == 0:
            rows.append(dict(load_lo=lo,load_hi=hi,avalanches=0,simulation=np.nan,theory=np.nan,rel_error_pct=np.nan,error_ci_low=np.nan,error_ci_high=np.nan))
            continue
        empirical, theory = sum_s/k, sum_th/k
        error = 100*(empirical/theory-1)
        valid = boot[:,i,2]>0
        boot_errors = 100*(boot[valid,i,1]/boot[valid,i,2]-1)
        ci = np.percentile(boot_errors,[2.5,97.5])
        rows.append(dict(load_lo=lo,load_hi=hi,avalanches=int(k),simulation=empirical,theory=theory,rel_error_pct=error,error_ci_low=ci[0],error_ci_high=ci[1]))
    return rows


def summarize_capacity(stresses, collapse_loads, law):
    a = np.array(stresses)
    xc, sc = law.critical()
    sd = float(a.std(ddof=1)); se = sd/np.sqrt(len(a))
    half = float(student_t.ppf(.975,len(a)-1)*se)
    return dict(repeats=len(a),critical_load_theory=xc,critical_load_sim_mean=float(np.mean(collapse_loads)),critical_stress_theory=sc,critical_stress_mean=float(a.mean()),critical_stress_sd=sd,critical_stress_se=se,critical_stress_ci_low=float(a.mean()-half),critical_stress_ci_high=float(a.mean()+half),bias=float(a.mean()-sc),relative_bias_pct=float(100*(a.mean()/sc-1)))


def baseline(out, full):
    rng = np.random.default_rng(42)
    loi = StrengthLaw()
    N, R = (100_000,100) if full else (2000,8)
    stats, loads, agg = [], [], []
    for i in range(R):
        b = simulate_bundle(loi.sample(rng,N))
        stats.append(b.critical_stress); loads.append(b.collapse_load)
        agg.append(bins_for_bundle(b,loi,BASE_BINS))
        if i == 0:
            first = b
    summary = summarize_capacity(stats,loads,loi)
    summary.update(n_fibers=N, seed=42, first_critical_stress=first.critical_stress,first_collapse_load=first.collapse_load,first_collapse_size=int(first.sizes[-1]))
    save_table([summary],out/'baseline_capacity.csv')
    save_table([dict(run=i+1,critical_stress=s,collapse_load=x) for i,(s,x) in enumerate(zip(stats,loads))],out/'baseline_runs.csv')
    rows = aggregate_bins(agg,BASE_BINS,np.random.default_rng(1042))
    frame = save_table(rows,out/'baseline_avalanche_bins.csv')
    compare = []
    for lo, paper_sim, paper_th in PAPER:
        r = next(v for v in rows if abs(v['load_lo']-lo)<1e-9)
        compare.append(dict(**r,paper_simulation=paper_sim,paper_theory=paper_th))
    save_table(compare,out/'baseline_paper_comparison.csv')
    fig, axes = plt.subplots(1,3,figsize=(13,3.8))
    x=np.linspace(0,1,601)
    axes[0].plot(x,loi.capacity(x),color=BLUE,label='Continuum')
    step=max(1,N//3000)
    axes[0].plot(first.strengths[::step],first.forces[::step]/N,color=ORANGE,alpha=.75,label='Sample capacity')
    axes[0].scatter([first.collapse_load],[first.critical_stress],c=GREEN,zorder=3,label='Sample maximum')
    axes[0].set(xlabel='Fiber load $x$',ylabel='Force per original fiber $\\sigma$',title='Mechanical capacity'); axes[0].legend(fontsize=8)
    mid=(frame.load_lo+frame.load_hi)/2
    axes[1].plot(mid,frame.theory,color=BLUE,label='Branching approximation')
    axes[1].scatter(mid,frame.simulation,s=12,c=ORANGE,label='Mechanical simulation')
    axes[1].set(xlabel='Starting load $x$',ylabel='Mean avalanche size',title='Nonterminal avalanches'); axes[1].legend(fontsize=8)
    axes[2].scatter(first.start_loads[:-1],first.sizes[:-1],s=4,alpha=.3,c=BLUE,label='Nonterminal')
    axes[2].scatter(first.start_loads[-1],first.sizes[-1],s=35,c=ORANGE,label='Final collapse')
    axes[2].set(xlabel='Starting load $x$',ylabel='Avalanche size',yscale='log',title='One bundle'); axes[2].legend(fontsize=8)
    savefig(fig,out/'figures/01_baseline.png')
    return summary


def branching_experiment(out, full):
    rng=np.random.default_rng(2026); trials=20_000 if full else 2000
    rows=[]
    for x in [.52,.55,.60,.65]:
        mu=float(StrengthLaw().mu(x)); z=np.ones(trials,dtype=int); status=np.zeros(trials,dtype=int)
        for _ in range(500):
            active=np.flatnonzero(status==0)
            if not len(active): break
            z[active]=rng.poisson(mu*z[active])
            status[active[z[active]==0]]=1
            status[active[z[active]>=1000]]=2
        extinct=(status==1).sum(); cutoff=(status==2).sum(); unresolved=(status==0).sum()
        rows.append(dict(load=x,mu=mu,trials=trials,extinct=int(extinct),population_cutoff=int(cutoff),unresolved=int(unresolved),cutoff_extinction_fraction=extinct/trials,cutoff_extinction_plus_unresolved_fraction=(extinct+unresolved)/trials,theory_q=extinction_probability(mu)))
    save_table(rows,out/'baseline_extinction.csv')
    # The threshold estimate is not a rigorous bound on true q: a trajectory that
    # reaches cutoff could still die. For mu>1 that probability is q**1000 or less.


def tree_experiment(out,full):
    t=np.array([2.,2.3,2.4,4.,12.]); trees=[reconstruct_tree(t,order=o) for o in ['ascending','descending']]
    rows=[]
    for order, tree in zip(['ascending','descending'],trees):
        for i, n in enumerate(tree.nodes):
            rows.append(dict(order=order,processing_step=i+1,fiber_rank=n.fiber,strength=t[n.fiber],parent_rank='' if n.parent is None else n.parent,generation=n.generation,load_before=n.load_before,load_after=n.load_after,children=';'.join(map(str,n.children))))
    save_table(rows,out/'tree_example.csv')
    fig,ax=plt.subplots(1,2,figsize=(8,3.9))
    positions={0:(.5,.86),1:(.25,.53),2:(.75,.53)}
    for a, tree, order in zip(ax,trees,['Ascending sibling order','Descending sibling order']):
        d=next(n for n in tree.nodes if n.fiber==3)
        pos=positions|{3:(positions[d.parent][0],.2)}
        for node in tree.nodes:
            if node.parent is not None:
                x1,y1=pos[node.parent]; x2,y2=pos[node.fiber]
                a.plot([x1,x2],[y1,y2],c=GREEN if node.fiber==3 else '#8297a8',lw=2,zorder=1)
        for node in tree.nodes:
            xx,yy=pos[node.fiber]; a.scatter(xx,yy,s=650,c=GREEN if node.fiber==3 else BLUE,zorder=2,edgecolors='white',linewidth=1.5); a.text(xx,yy,chr(65+node.fiber),color='white',ha='center',va='center',weight='bold')
            a.text(xx+.1,yy,f'T={t[node.fiber]:g}',va='center',fontsize=9)
        a.set(xlim=(0,1.05),ylim=(0,1),title=order); a.axis('off')
    fig.suptitle('Same physical avalanche; different bookkeeping parent for D\nGenerations: 1, 2, 1 | 4 failures; fifth fiber survives',fontsize=12)
    savefig(fig,out/'figures/02_parent_assignment.png')
    rng=np.random.default_rng(2061); count=0; changed=0; multi=0; checked_bundles=60 if full else 5
    for _ in range(checked_bundles):
        b=simulate_bundle(rng.random(2000 if full else 100))
        for i,j in zip(b.starts,b.ends):
            if j-i < 2: continue
            a=reconstruct_tree(b.strengths,int(i),presorted=True,order='ascending')
            d=reconstruct_tree(b.strengths,int(i),presorted=True,order='descending')
            waves=simultaneous_waves(b.strengths,int(i),presorted=True)
            assert a.size==d.size==j-i and np.array_equal(a.generations,waves) and np.array_equal(d.generations,waves)
            pa={n.fiber:n.parent for n in a.nodes}; pdict={n.fiber:n.parent for n in d.nodes}
            changed+=int(pa!=pdict); multi+=int(any(len(n.children)>1 for n in a.nodes)); count+=1
    save_table([dict(bundles=checked_bundles,multifiber_avalanches_checked=count,all_sizes_and_generations_match=True,trees_with_changed_parent_mapping=changed,trees_with_branching=multi)],out/'tree_invariance.csv')


def stats_experiment(out,full):
    trials=5000 if full else 180; n=2000 if full else 200
    rng=np.random.default_rng(2072); brng=np.random.default_rng(3072)
    rows=[]; dist_rows=[]; law=StrengthLaw(); loads=[.20,.40,.48]
    fig,axes=plt.subplots(2,3,figsize=(12,7))
    for j,x in enumerate(loads):
        result, y=forced_root_trials(law,x,n,trials,rng,brng); rows.append(result)
        mu=result['mu_poisson']; k=np.arange(6)
        obs=np.bincount(np.minimum(y,5),minlength=6)/trials
        th=np.r_[poisson.pmf(k[:5],mu),poisson.sf(4,mu)]
        for kk,oo,tt in zip(k,obs,th): dist_rows.append(dict(load=x,offspring='5+' if kk==5 else str(kk),empirical_probability=oo,poisson_probability=tt))
        a=axes[0,j]; a.bar(k-.18,obs,.36,color=ORANGE,label='Sampled strengths'); a.bar(k+.18,th,.36,color=BLUE,label='Poisson'); a.set(xticks=k,xticklabels=['0','1','2','3','4','5+'],xlabel='Root offspring count',ylabel='Probability',title=f'x = {x:.2f}, μ = {mu:.3f}'); a.legend(fontsize=8)
        a=axes[1,j]; vals=[result['sibling_r'],result['residual_r']]; low=[result['sibling_r_lo'],result['residual_r_lo']]; high=[result['sibling_r_hi'],result['residual_r_hi']]
        a.axhline(0,c='#64748b',ls='--',lw=1)
        for i,(v,l,h) in enumerate(zip(vals,low,high)):
            if np.isfinite(v):
                a.plot([i,i],[l,h],color=GREEN,lw=2); a.scatter(i,v,color=GREEN)
            else: a.text(i,0,'N/A',ha='center')
        a.set(xticks=[0,1],xticklabels=['Raw counts','State residuals'],xlim=(-.5,1.5),ylim=(-1,1),ylabel='Pearson r (95% bootstrap interval)',title=f"{result['sibling_pairs']} independent sibling pairs")
    save_table(rows,out/'offspring_diagnostics.csv'); save_table(dist_rows,out/'offspring_distribution.csv')
    savefig(fig,out/'figures/03_offspring_validation.png')
    fig,ax=plt.subplots(1,2,figsize=(8.5,3.7)); xx=[r['load'] for r in rows]
    ax[0].plot(xx,[r['nonterminal_mu_drift_mean'] for r in rows],'o-',c=BLUE,label='Mean'); ax[0].plot(xx,[r['nonterminal_mu_drift_p95'] for r in rows],'o-',c=ORANGE,label='95th percentile'); ax[0].set(xlabel='Initial fiber load',ylabel='Increase in continuum μ',title='Nonterminal avalanche mean drift'); ax[0].legend()
    ax[1].plot(xx,[r['terminal_fraction'] for r in rows],'o-',c=ORANGE); ax[1].set(xlabel='Initial fiber load',ylabel='Fraction of trials',title='Complete remaining-bundle collapse')
    savefig(fig,out/'figures/04_mean_drift.png')


def scaling_experiment(out,full):
    sizes=[100,1000,10000,100000,1000000] if full else [100,1000,4000]
    R=100 if full else 8; law=StrengthLaw(); bins=[(.39,.4),(.48,.49)]
    summary=[]; bin_rows=[]; run_rows=[]
    for N in sizes:
        rng=np.random.default_rng(np.random.SeedSequence([2093,N])); agg=[]; stresses=[]; loads=[]
        for i in range(R):
            b=simulate_bundle(law.sample(rng,N)); stresses.append(b.critical_stress); loads.append(b.collapse_load); agg.append(bins_for_bundle(b,law,bins)); run_rows.append(dict(n_fibers=N,run=i+1,stress=b.critical_stress,collapse_load=b.collapse_load))
        r=summarize_capacity(stresses,loads,law); summary.append(dict(n_fibers=N,**r))
        bin_rows.extend(dict(n_fibers=N,**r) for r in aggregate_bins(agg,bins,np.random.default_rng(3093+N)))
    df=save_table(summary,out/'scaling_capacity.csv'); bf=save_table(bin_rows,out/'scaling_avalanche_bins.csv'); save_table(run_rows,out/'scaling_runs.csv')
    slope, intercept=np.polyfit(np.log(df.n_fibers),np.log(df.critical_stress_sd),1)
    save_table([dict(metric='sample standard deviation',log_log_slope=slope,prefactor=np.exp(intercept),n_sizes=len(sizes),interpretation='descriptive log-log fit, not a universal exponent')],out/'scaling_fit.csv')
    fig,ax=plt.subplots(1,3,figsize=(12,3.8)); n=df.n_fibers
    ax[0].errorbar(n,df.critical_stress_mean,yerr=[df.critical_stress_mean-df.critical_stress_ci_low,df.critical_stress_ci_high-df.critical_stress_mean],fmt='o-',c=BLUE,capsize=3,label='Mean ± 95% CI'); ax[0].axhline(.25,c=GREEN,ls='--',label='Continuum'); ax[0].set(xscale='log',xlabel='Original bundle size N',ylabel='Critical normalized stress',title='Capacity convergence'); ax[0].legend(fontsize=8)
    ax[1].loglog(n,df.critical_stress_sd,'o-',c=BLUE,label='Across-bundle SD'); ax[1].loglog(n,np.exp(intercept)*n**slope,'--',c=ORANGE,label=f'Fit slope {slope:.2f}'); ax[1].set(xlabel='Original bundle size N',ylabel='Critical stress SD',title='Finite-size variability'); ax[1].legend(fontsize=8)
    for lo,g in bf.groupby('load_lo'):
        valid=g.dropna(subset=['rel_error_pct']); ax[2].plot(valid.n_fibers,valid.rel_error_pct,'o-',label=f'x ∈ [{lo:.2f}, {lo+.01:.2f})'); ax[2].fill_between(valid.n_fibers,valid.error_ci_low,valid.error_ci_high,alpha=.14)
    ax[2].axhline(0,c=GREEN,ls='--'); ax[2].set(xscale='log',xlabel='Original bundle size N',ylabel='Signed relative error (%)',title='Avalanche-mean error'); ax[2].legend(fontsize=8)
    savefig(fig,out/'figures/05_finite_size_scaling.png')


def generalize_experiment(out,full):
    cases=[StrengthLaw(),StrengthLaw('weibull',1.5,1),StrengthLaw('weibull',2,1),StrengthLaw('weibull',5,1),StrengthLaw('weibull',2,1.5)]
    N,R=(100000,60) if full else (2000,8)
    rows=[]; brows=[]; runs=[]
    fig,axes=plt.subplots(1,2,figsize=(10,4))
    for i,law in enumerate(cases):
        rng=np.random.default_rng(2114+i); xc,sc=law.critical(); bins=[(.78*xc,.8*xc),(.94*xc,.96*xc)]; stresses=[]; loads=[]; agg=[]
        label='Uniform' if law.name=='uniform' else f'Weibull k={law.shape:g}, λ={law.scale:g}'
        for j in range(R):
            b=simulate_bundle(law.sample(rng,N)); stresses.append(b.critical_stress); loads.append(b.collapse_load); agg.append(bins_for_bundle(b,law,bins)); runs.append(dict(case=label,run=j+1,critical_stress=b.critical_stress,collapse_load=b.collapse_load))
        summary=summarize_capacity(stresses,loads,law); rows.append(dict(case=label,distribution=law.name,shape=law.shape if law.name=='weibull' else np.nan,scale=law.scale if law.name=='weibull' else np.nan,n_fibers=N,**summary))
        for j,r in enumerate(aggregate_bins(agg,bins,np.random.default_rng(3114+i))): brows.append(dict(case=label,relative_load_interval=['0.78–0.80 xc','0.94–0.96 xc'][j],**r))
        xx=np.linspace(0, 2.7,650); axes[0].plot(xx,law.capacity(xx),label=label); axes[0].scatter(xc,sc,s=20)
    df=save_table(rows,out/'generalized_capacity.csv'); save_table(brows,out/'generalized_avalanche_bins.csv'); save_table(runs,out/'generalized_runs.csv')
    axes[0].set(xlabel='Fiber load x',ylabel='Normalized stress σ',title='Distribution-dependent capacity'); axes[0].legend(fontsize=8)
    y=np.arange(len(df)); rel=df.relative_bias_pct; lower=100*(df.critical_stress_ci_low/df.critical_stress_theory-1); upper=100*(df.critical_stress_ci_high/df.critical_stress_theory-1); axes[1].errorbar(rel,y,xerr=[rel-lower,upper-rel],fmt='o',color=ORANGE,label='Mean ± 95% CI',capsize=3); axes[1].axvline(0,color=GREEN,ls='--',label='Analytical maximum'); axes[1].set(yticks=y,yticklabels=df.case,xlabel='Signed capacity error (%)',title='Relative error in critical stress'); axes[1].invert_yaxis(); axes[1].legend(fontsize=8)
    savefig(fig,out/'figures/06_generalized_distributions.png')


def run_all(out,profile='full'):
    out=Path(out); (out/'figures').mkdir(parents=True,exist_ok=True)
    full=profile=='full'
    for name,task in [('Baseline mechanics',baseline),('Idealized extinction',branching_experiment),('Parent assignment',tree_experiment),('Statistical diagnostics',stats_experiment),('Finite-size scaling',scaling_experiment),('Generalized distributions',generalize_experiment)]:
        print(name,flush=True); task(out,full)
    metadata={'profile':profile,'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'pandas':pd.__version__,'matplotlib':matplotlib.__version__,'seeds':{'baseline':42,'extinction':2026,'tree_invariance':2061,'offspring_trials':2072,'scaling_base':2093,'generalized_base':2114},'notes':'Results are generated from independent sampled strengths except the idealized extinction experiment. Full configuration is in experiments.py.'}
    (out/'run_metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
    print('Completed:',out,flush=True)
