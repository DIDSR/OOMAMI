"""Configurable priority simulations, with per-study state."""
from __future__ import annotations
import numpy as np
from pathlib import Path
from typing import Dict, Iterable
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import norm
from .config import DesignConfig
from .design import scale_from_median, weibull_survival, rmst_from_curve, build_baseline_curves, d_prime_from_operating_point, operating_point, delta_rmst, outcome_optimal_threshold, delta_gradient, sample_from_curve, apply_censoring, km_rmst_greenwood, analytic_variance, neyman_enrichment_fraction, survival_variance_constant_for_total_n, assay_variance_fixed_validation, required_n_for_power, required_n_for_precision, wilson_interval, estimate_binormal_dprime, quality_adjusted_cell_utility

class DesignStudy:
    """One independent simulation context; constructing it does not create files or plots.

    Model state belongs to the instance. Never mutate module globals to configure a run.
    """
    def __init__(self, cfg: DesignConfig | None = None, n_grid: int = 20_000):
        self.cfg = cfg or DesignConfig()
        self.time_grid, self.curves = build_baseline_curves(self.cfg, n_grid)
        self.true_rmst = {name: rmst_from_curve(self.time_grid, curve, self.cfg.tau) for name, curve in self.curves.items()}
        self.d_prime = d_prime_from_operating_point(self.cfg.sensitivity_stated, self.cfg.specificity_stated)
        self.threshold = outcome_optimal_threshold(self.d_prime, self.true_rmst, self.cfg.mu_target)
        self.sensitivity, self.specificity = operating_point(self.d_prime, self.threshold)
        self.delta = delta_rmst(self.true_rmst, self.cfg.mu_target, self.sensitivity, self.specificity)

    def simulate_cell(self, curve_name: str, n: int, rng: np.random.Generator, cfg: DesignConfig=None):
        if cfg is None:
            cfg = self.cfg
        if cfg != self.cfg:
            raise ValueError("Construct another DesignStudy to change configuration.")
        event_times = sample_from_curve(self.time_grid, self.curves[curve_name], n, rng)
        times, events = apply_censoring(event_times, rng, cfg)
        return km_rmst_greenwood(times, events, cfg.tau)

    def estimate_variance_constants(self, n_large: int=120000, seed: int=20260930) -> pd.DataFrame:
        rng = np.random.default_rng(seed)
        rows = []
        for name in ['A+', 'E+', 'A-', 'E-']:
            estimate, variance, support = self.simulate_cell(name, n_large, rng)
            rows.append({'cell': name, 'true RMST': self.true_rmst[name], 'large-sample estimate': estimate, 'n * Greenwood variance': n_large * variance, 'support through tau': support})
        return pd.DataFrame(rows).set_index('cell')

    def simulate_roc_bootstrap(self, n_positive: int=None, n_negative: int=None, n_boot: int=1500, seed: int=20261001):
        rng = np.random.default_rng(seed)
        n_positive = self.cfg.n_roc_positive if n_positive is None else n_positive
        n_negative = self.cfg.n_roc_negative if n_negative is None else n_negative
        if min(n_positive, n_negative) < 2 or n_boot < 1:
            raise ValueError("Bootstrap requires at least two scores per group and one replicate.")
        pos = rng.normal(self.d_prime, 1.0, size=n_positive)
        neg = rng.normal(0.0, 1.0, size=n_negative)
        d_hat = estimate_binormal_dprime(pos, neg)
        boot = np.empty(n_boot)
        for b in range(n_boot):
            p = pos[rng.integers(0, n_positive, n_positive)]
            n = neg[rng.integers(0, n_negative, n_negative)]
            boot[b] = estimate_binormal_dprime(p, n)
        fpr_grid = np.linspace(0.01, 0.99, 199)
        z_fpr = norm.ppf(fpr_grid)
        roc_hat = norm.cdf(d_hat + z_fpr)
        roc_boot = norm.cdf(boot[:, None] + z_fpr[None, :])
        lower, upper = np.quantile(roc_boot, [self.cfg.alpha_two_sided / 2, 1 - self.cfg.alpha_two_sided / 2], axis=0)
        c_boot = np.array([outcome_optimal_threshold(d, self.true_rmst, self.cfg.mu_target) for d in boot])
        eta_boot = norm.cdf(boot - c_boot)
        zeta_boot = norm.cdf(c_boot)
        delta_boot = np.array([delta_rmst(self.true_rmst, self.cfg.mu_target, e, z, comparator='A') for e, z in zip(eta_boot, zeta_boot)])
        c_hat = outcome_optimal_threshold(d_hat, self.true_rmst, self.cfg.mu_target)
        eta_hat, zeta_hat = operating_point(d_hat, c_hat)
        return {'positive_scores': pos, 'negative_scores': neg, 'd_hat': d_hat, 'd_boot': boot, 'fpr': fpr_grid, 'roc_hat': roc_hat, 'roc_lower': lower, 'roc_upper': upper, 'c_hat': c_hat, 'eta_hat': eta_hat, 'zeta_hat': zeta_hat, 'eta_boot': eta_boot, 'zeta_boot': zeta_boot, 'delta_boot': delta_boot}

    def simulate_trial_once(self, total_n: int, enrolled_positive_fraction: float, n_roc_positive: int, n_roc_negative: int, threshold: float, rng: np.random.Generator, cfg: DesignConfig=None):
        if cfg is None:
            cfg = self.cfg
        if cfg != self.cfg:
            raise ValueError("Construct another DesignStudy to change configuration.")
        n_pos = int(round(total_n * enrolled_positive_fraction))
        n_neg = total_n - n_pos
        counts = {'A+': n_pos // 2, 'E+': n_pos - n_pos // 2, 'A-': n_neg // 2, 'E-': n_neg - n_neg // 2}
        estimates: Dict[str, float] = {}
        variances: Dict[str, float] = {}
        support = True
        for name, n in counts.items():
            estimate, variance, cell_support = self.simulate_cell(name, n, rng, cfg)
            estimates[name] = estimate
            variances[name] = variance
            support = support and cell_support
        pos_scores = rng.normal(self.d_prime, 1.0, size=n_roc_positive)
        neg_scores = rng.normal(0.0, 1.0, size=n_roc_negative)
        eta_hat = float(np.mean(pos_scores >= threshold))
        zeta_hat = float(np.mean(neg_scores < threshold))
        if not support:
            return {'support': False, 'delta_hat': np.nan, 'se_hat': np.nan, 'survival_var': np.nan, 'assay_var': np.nan, 'eta_hat': eta_hat, 'zeta_hat': zeta_hat}
        delta_hat = delta_rmst(estimates, cfg.mu_target, eta_hat, zeta_hat, comparator='A')
        var_parts = analytic_variance(estimates, variances, cfg.mu_target, eta_hat, zeta_hat, n_roc_positive=n_roc_positive, n_roc_negative=n_roc_negative, comparator='A')
        return {'support': True, 'delta_hat': delta_hat, 'se_hat': np.sqrt(var_parts['total']), 'survival_var': var_parts['survival'], 'assay_var': var_parts['assay'], 'eta_hat': eta_hat, 'zeta_hat': zeta_hat}

    def run_coverage_simulation(self, total_ns: Iterable[int]=(600, 1500, 3000), enrolled_positive_fractions: Iterable[float]=(0.2, 0.5, 0.7), reps: int=500, seed: int=20261002) -> pd.DataFrame:
        total_ns, enrolled_positive_fractions = tuple(total_ns), tuple(enrolled_positive_fractions)
        if reps < 1 or any(n < 4 for n in total_ns) or any(not 0 < r < 1 for r in enrolled_positive_fractions):
            raise ValueError("Use reps >= 1, N >= 4 and interior enrollment fractions.")
        rows = []
        threshold = self.threshold
        master = np.random.SeedSequence(seed)
        designs = [(n, r) for n in total_ns for r in enrolled_positive_fractions]
        for (n, r), child in zip(designs, master.spawn(len(designs))):
            rng = np.random.default_rng(child)
            output = [self.simulate_trial_once(n, r, self.cfg.n_roc_positive, self.cfg.n_roc_negative, threshold, rng, self.cfg) for _ in range(reps)]
            df = pd.DataFrame(output)
            valid = df.loc[df['support']].copy()
            lower = valid['delta_hat'] - norm.ppf(1 - self.cfg.alpha_two_sided / 2) * valid['se_hat']
            upper = valid['delta_hat'] + norm.ppf(1 - self.cfg.alpha_two_sided / 2) * valid['se_hat']
            rows.append({'N': n, 'enrolled biomarker+ fraction': r, 'valid nonparametric RMST (%)': 100.0 * len(valid) / reps, 'mean delta_hat': valid['delta_hat'].mean(), 'bias': valid['delta_hat'].mean() - self.delta, 'empirical SE': valid['delta_hat'].std(ddof=1), 'mean analytic SE': valid['se_hat'].mean(), f'{100*(1-self.cfg.alpha_two_sided):g}% coverage': np.mean((lower <= self.delta) & (self.delta <= upper)), 'Pr(lower CI > 0)': np.mean(lower > 0)})
        return pd.DataFrame(rows)

    def operating_point_design_table(self, variance_constants: Dict[str, float], total_n: int=600, enrolled_positive_fraction: float=0.2, n_roc_positive: int=None, n_roc_negative: int=None):
        n_roc_positive = self.cfg.n_roc_positive if n_roc_positive is None else n_roc_positive
        n_roc_negative = self.cfg.n_roc_negative if n_roc_negative is None else n_roc_negative
        thresholds = np.linspace(-4.0, 4.0, 16001)
        eta = norm.cdf(self.d_prime - thresholds)
        zeta = norm.cdf(thresholds)
        d_plus = self.true_rmst['A+'] - self.true_rmst['E+']
        d_minus = self.true_rmst['E-'] - self.true_rmst['A-']
        delta = -self.cfg.mu_target * (1.0 - eta) * d_plus + (1.0 - self.cfg.mu_target) * zeta * d_minus
        v_constants = np.array([survival_variance_constant_for_total_n(variance_constants, enrolled_positive_fraction, self.cfg.mu_target, e, z, comparator='A') for e, z in zip(eta, zeta)])
        assay_var = (self.cfg.mu_target * d_plus) ** 2 * eta * (1.0 - eta) / n_roc_positive + ((1.0 - self.cfg.mu_target) * d_minus) ** 2 * zeta * (1.0 - zeta) / n_roc_negative
        se = np.sqrt(v_constants / total_n + assay_var)
        lower = delta - norm.ppf(1 - self.cfg.alpha_two_sided / 2) * se
        upper = delta + norm.ppf(1 - self.cfg.alpha_two_sided / 2) * se
        frame = pd.DataFrame({'threshold': thresholds, 'sensitivity': eta, 'specificity': zeta, 'delta': delta, 'se': se, 'lower': lower, 'upper': upper, 'ci_width': 2 * norm.ppf(1 - self.cfg.alpha_two_sided / 2) * se})
        return frame

    def save_core_figures(self, variance_constants: Dict[str, float], roc_result: dict, output_dir: str | Path):
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        fig, ax = plt.subplots(figsize=(7.2, 5.4))
        ax.fill_between(roc_result['fpr'], roc_result['roc_lower'], roc_result['roc_upper'], alpha=0.22, label=f'{100*(1-self.cfg.alpha_two_sided):g}% pointwise bootstrap band')
        ax.plot(roc_result['fpr'], roc_result['roc_hat'], lw=2.0, label='fitted binormal ROC')
        ax.plot([0, 1], [0, 1], linestyle='--', linewidth=1.0)
        ax.scatter([1 - roc_result['zeta_hat']], [roc_result['eta_hat']], marker='*', s=170, edgecolor='black', label='estimated outcome-optimal point', zorder=5)
        ax.set(xlabel='False-positive rate', ylabel='Sensitivity', xlim=(0, 1), ylim=(0, 1), title=f"ROC uncertainty from an independent {len(roc_result['positive_scores'])}+/{len(roc_result['negative_scores'])}- study")
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(output_dir / 'roc_bootstrap_band.png', dpi=180)
        plt.close(fig)
        r_grid = np.linspace(0.05, 0.95, 181)
        external = assay_variance_fixed_validation(self.true_rmst, self.cfg.mu_target, self.sensitivity, self.specificity, self.cfg.n_roc_positive, self.cfg.n_roc_negative)
        v_grid = np.array([survival_variance_constant_for_total_n(variance_constants, r, self.cfg.mu_target, self.sensitivity, self.specificity, comparator='A') for r in r_grid])
        se_grid = np.sqrt(v_grid / 600.0 + external)
        r_star = neyman_enrichment_fraction(variance_constants, self.cfg.mu_target, self.sensitivity, self.specificity, comparator='A')
        fig, ax = plt.subplots(figsize=(7.2, 5.2))
        ax.plot(r_grid, 2 * norm.ppf(1 - self.cfg.alpha_two_sided / 2) * se_grid, lw=2.0)
        ax.axvline(r_star, linestyle='--', linewidth=1.3, label=f'minimum at r={r_star:.3f}')
        ax.axvline(0.5, linestyle=':', linewidth=1.3, label='unenriched r=0.50')
        ax.set(xlabel='Fraction of enrolled patients who are truly biomarker-positive', ylabel=f'Expected {100*(1-self.cfg.alpha_two_sided):g}% CI width for delta RMST (months)', title='Enrichment changes precision for the target-population estimand')
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(output_dir / 'enrichment_ci_width.png', dpi=180)
        plt.close(fig)
        op = self.operating_point_design_table(variance_constants, total_n=600, enrolled_positive_fraction=0.2, n_roc_positive=self.cfg.n_roc_positive, n_roc_negative=self.cfg.n_roc_negative)
        i_mean = int(op['delta'].idxmax())
        i_lcb = int(op['lower'].idxmax())
        fig, ax = plt.subplots(figsize=(7.4, 5.3))
        ax.plot(op['threshold'], op['delta'], lw=2.0, label='true delta RMST')
        ax.plot(op['threshold'], op['lower'], lw=2.0, label=f'expected lower {100*(1-self.cfg.alpha_two_sided):g}% confidence limit')
        ax.axhline(0.0, linewidth=1.0, linestyle='--')
        ax.scatter(op.loc[i_mean, 'threshold'], op.loc[i_mean, 'delta'], marker='*', s=150, edgecolor='black', label='mean-utility optimum', zorder=5)
        ax.scatter(op.loc[i_lcb, 'threshold'], op.loc[i_lcb, 'lower'], marker='o', s=70, edgecolor='black', label='lower-bound optimum', zorder=5)
        ax.set(xlabel='Biomarker threshold c (negative scores ~ N(0,1))', ylabel='Months', title='The utility-optimal threshold does not minimize CI width', xlim=(-2.5, 2.5))
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(output_dir / 'operating_point_precision.png', dpi=180)
        plt.close(fig)

    def make_summary_tables(self, variance_constant_table: pd.DataFrame, roc_result: dict):
        v = variance_constant_table['n * Greenwood variance'].to_dict()
        operating = []
        points = {'Stated': norm.ppf(self.cfg.specificity_stated), 'Youden': self.d_prime / 2.0, 'Outcome-optimal': self.threshold}
        for name, c in points.items():
            eta, zeta = operating_point(self.d_prime, c)
            operating.append({'point': name, 'threshold': c, 'sensitivity': eta, 'specificity': zeta, 'delta vs all A': delta_rmst(self.true_rmst, self.cfg.mu_target, eta, zeta, 'A'), 'delta vs all E': delta_rmst(self.true_rmst, self.cfg.mu_target, eta, zeta, 'E')})
        operating_table = pd.DataFrame(operating).set_index('point')
        r_star_a = neyman_enrichment_fraction(v, self.cfg.mu_target, self.sensitivity, self.specificity, comparator='A')
        r_star_e = neyman_enrichment_fraction(v, self.cfg.mu_target, self.sensitivity, self.specificity, comparator='E')
        external = assay_variance_fixed_validation(self.true_rmst, self.cfg.mu_target, self.sensitivity, self.specificity, self.cfg.n_roc_positive, self.cfg.n_roc_negative)
        enrich_rows = []
        for r in [0.2, r_star_a, 0.5, 0.7]:
            vc = survival_variance_constant_for_total_n(v, r, self.cfg.mu_target, self.sensitivity, self.specificity, comparator='A')
            se_600 = np.sqrt(vc / 600.0 + external)
            enrich_rows.append({'enrolled biomarker+ fraction': r, 'expected SE at N=600': se_600, f'expected {100*(1-self.cfg.alpha_two_sided):g}% CI width': 2 * norm.ppf(1 - self.cfg.alpha_two_sided / 2) * se_600, f'N for {100*self.cfg.power:g}% power, survival only': required_n_for_power(self.delta, vc, external_variance=0.0, alpha_one_sided=self.cfg.alpha_two_sided / 2, power=self.cfg.power), f'N for {100*self.cfg.power:g}% power, plus {self.cfg.n_roc_positive}+/{self.cfg.n_roc_negative}- ROC study': required_n_for_power(self.delta, vc, external_variance=external, alpha_one_sided=self.cfg.alpha_two_sided / 2, power=self.cfg.power)})
        enrichment_table = pd.DataFrame(enrich_rows)
        roc_summary = pd.DataFrame({'estimate': [roc_result['d_hat'], norm.cdf(roc_result['d_hat'] / np.sqrt(2.0)), roc_result['eta_hat'], roc_result['zeta_hat'], delta_rmst(self.true_rmst, self.cfg.mu_target, roc_result['eta_hat'], roc_result['zeta_hat'], comparator='A')], f'bootstrap {100*self.cfg.alpha_two_sided/2:g}%': [np.quantile(roc_result['d_boot'], self.cfg.alpha_two_sided / 2), np.quantile(norm.cdf(roc_result['d_boot'] / np.sqrt(2.0)), self.cfg.alpha_two_sided / 2), np.quantile(roc_result['eta_boot'], self.cfg.alpha_two_sided / 2), np.quantile(roc_result['zeta_boot'], self.cfg.alpha_two_sided / 2), np.quantile(roc_result['delta_boot'], self.cfg.alpha_two_sided / 2)], f'bootstrap {100*(1-self.cfg.alpha_two_sided/2):g}%': [np.quantile(roc_result['d_boot'], 1 - self.cfg.alpha_two_sided / 2), np.quantile(norm.cdf(roc_result['d_boot'] / np.sqrt(2.0)), 1 - self.cfg.alpha_two_sided / 2), np.quantile(roc_result['eta_boot'], 1 - self.cfg.alpha_two_sided / 2), np.quantile(roc_result['zeta_boot'], 1 - self.cfg.alpha_two_sided / 2), np.quantile(roc_result['delta_boot'], 1 - self.cfg.alpha_two_sided / 2)]}, index=['d-prime', 'AUC', 'optimal sensitivity', 'optimal specificity', 'delta RMST (ROC uncertainty only)'])
        op_frame = self.operating_point_design_table(v)
        i_mean = int(op_frame['delta'].idxmax())
        i_lcb = int(op_frame['lower'].idxmax())
        c_stated = norm.ppf(self.cfg.specificity_stated)
        i_stated = int(np.argmin(np.abs(op_frame['threshold'].to_numpy() - c_stated)))
        op_selected = op_frame.loc[[i_mean, i_lcb, i_stated]].copy()
        op_selected.index = ['Outcome-optimal mean', 'Best expected lower CI bound', f'Stated {self.cfg.sensitivity_stated:.2f}/{self.cfg.specificity_stated:.2f}']
        comparator_table = pd.DataFrame({'estimand': ['delta vs treat-all A', 'delta vs treat-all E'], 'precision-optimal enrolled biomarker+ fraction': [r_star_a, r_star_e], 'interpretation': ['Information is dominated by correctly switching biomarker-negative patients to E.', 'Information is more heavily weighted toward keeping biomarker-positive patients on A.']}).set_index('estimand')
        return {'operating_points': operating_table, 'enrichment': enrichment_table, 'roc_summary': roc_summary, 'operating_point_precision': op_selected, 'comparator_enrichment': comparator_table, 'r_star_A': r_star_a, 'r_star_E': r_star_e, 'external_assay_variance': external}
