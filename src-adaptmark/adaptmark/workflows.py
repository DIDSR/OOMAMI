"""Small reproducible entry points composing public package functions."""
from pathlib import Path
import numpy as np
import pandas as pd
from . import DesignStudy, DesignConfig, TrialDesign, build_scenario, roc_gain
from .data import data_path
from .historical import load_digitized_km, fit_historical_weibull

def fit_example_history():
    data = load_digitized_km(data_path('km_PIK3CA_wildtype_steps.csv'))
    return {arm: fit_historical_weibull(d.time_months, d.pfs_frac, {'abemaciclib+fulvestrant':16.9,'placebo+fulvestrant':12.3}[arm]) for arm,d in data.groupby('arm')}

def fitted_scenario(mu_decomposition=0.5, median_a_plus=28., median_e_population=12., median_e_plus=7., horizon=57.):
    fit = fit_example_history()['abemaciclib+fulvestrant']
    scenario = build_scenario(mu_decomposition, fit.shape, fit.scale, median_a_plus, median_e_population, median_e_plus, horizon)
    if not all(scenario['valid'].values()):
        raise ValueError('Assumed mixture produces an invalid residual survival curve.')
    return scenario

def run_example(output_dir='outputs/baseline', seed=7):
    import matplotlib.pyplot as plt
    from .simulation import run_cohort
    from .plotting import plot_km_panels, plot_roc_surface
    out=Path(output_dir); out.mkdir(parents=True,exist_ok=True)
    fits=fit_example_history(); fit=fits['abemaciclib+fulvestrant']; sc=fitted_scenario()
    gain=roc_gain(sc,48,.8,.6,mu_target=.5)
    cohort=run_cohort(sc,600,seed,28,12,7,fit.scale,censor=True)
    fig,axes=plt.subplots(1,2,figsize=(13,5)); plot_km_panels(sc,cohort,*axes,600)
    fig.tight_layout(); fig.savefig(out/'survival.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,6)); mesh=plot_roc_surface(gain,ax)
    fig.colorbar(mesh,ax=ax,label='RMST gain vs all A (months)'); fig.tight_layout(); fig.savefig(out/'roc_gain.png',dpi=180); plt.close(fig)
    design=TrialDesign(sc); rows=[]
    for c in np.linspace(-2,.65,107):
        eta,zeta=design.binormal(c)
        if design.delta_A(eta,zeta) <= 0: continue
        rows.append(dict(threshold=c,sensitivity=eta,specificity=zeta,**design.design_sizes(eta,zeta),**design.design_P_total_n(eta,zeta),P_internal=design.design_P_internal(eta,zeta)))
    pd.DataFrame(rows).to_csv(out/'trial_design_BCP.csv',index=False)
    scalars={k:v for k,v in gain.items() if np.isscalar(v) and not isinstance(v,str) or isinstance(v,str)}
    pd.Series(scalars).to_csv(out/'baseline_summary.csv')
    pd.DataFrame([dict(arm=k,shape=v.shape,scale=v.scale,median=v.median) for k,v in fits.items()]).to_csv(out/'historical_fits.csv',index=False)
    return gain

def run_priority(output_dir='outputs/priorities', cfg=None, n_large=120_000, n_boot=1500, reps=500, seed=20261002):
    study=DesignStudy(cfg); out=Path(output_dir); out.mkdir(parents=True,exist_ok=True)
    variance=study.estimate_variance_constants(n_large=n_large)
    roc=study.simulate_roc_bootstrap(study.cfg.n_roc_positive,study.cfg.n_roc_negative,n_boot=n_boot)
    tables=study.make_summary_tables(variance,roc)
    study.save_core_figures(variance['n * Greenwood variance'].to_dict(),roc,out)
    coverage=study.run_coverage_simulation(reps=reps,seed=seed)
    variance.to_csv(out/'variance_constants.csv'); coverage.to_csv(out/'coverage_simulation.csv',index=False)
    for name,table in tables.items():
        if isinstance(table,pd.DataFrame):table.to_csv(out/(name+'.csv'))
    return study,tables,coverage
