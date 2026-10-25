"""Original notebook strategy, test-negative, and plug-in design comparisons."""
from __future__ import annotations
import numpy as np
from scipy.stats import norm
from .survival import rmst_from_curve
from .simulation import sample_from_curve, apply_censoring
from .scenarios import adaptive_survival_curve
from .assay import predictive_values, roc_gain

class TrialDesign:
    """Original ADAPT B/C/P research-design approximations, conditional on fixed curves.

    B: strategy RCT; C: randomize test-negatives; P: four-cell plug-in synthesis.
    The internal-ROC P option preserves the notebook's independence approximation.
    """
    def __init__(self, scenario, tau=48.0, mu_target=0.5, sensitivity=0.8, specificity=0.6,
                 accrual=18.0, dropout_annual=0.1, alpha=0.05, power=0.8):
        if not all(scenario['valid'].values()):
            raise ValueError("Invalid residual subgroup survival curves.")
        if not 0 < mu_target < 1 or not 0 < tau <= scenario['horizon']:
            raise ValueError("Require interior target prevalence and tau within horizon.")
        self.SC, self.T, self.MU = scenario, scenario['t'], mu_target
        self.TAU, self.HORIZON, self.ACCRUAL, self.DROPOUT_ANNUAL = tau, scenario['horizon'], accrual, dropout_annual
        self.DPRIME = norm.ppf(sensitivity) + norm.ppf(specificity)
        self.ZA, self.ZB = norm.ppf(1-alpha/2), norm.ppf(power)
        self.K = (self.ZA+self.ZB)**2
        self.GROUPS = ['A_plus', 'A_minus', 'E_plus', 'E_minus']
        self.U = {g: rmst_from_curve(self.T, scenario['S_'+g], tau) for g in self.GROUPS}
        self.S2 = {g: self.rmst_unit_variance(self.T, scenario['S_'+g]) for g in self.GROUPS}
        self.D_PLUS = self.U['A_plus']-self.U['E_plus']
        self.D_MINUS = self.U['E_minus']-self.U['A_minus']
        self.opt = roc_gain(scenario, tau, sensitivity, specificity, mu_target=mu_target)

    def binormal(self, c, dprime=None):
        """Threshold c: negatives ~ N(0,1), positives ~ N(d',1). Returns (eta, zeta)."""
        if dprime is None:
            dprime = self.DPRIME
        return (norm.cdf(dprime - c), norm.cdf(c))

    def censor_survival(self, t, accrual=None, cutoff=None, dropout_annual=None):
        """G(t)=P(C>t) matching apply_censoring(): uniform entry, admin cutoff, exp dropout."""
        if accrual is None:
            accrual = self.ACCRUAL
        if cutoff is None:
            cutoff = self.HORIZON
        if dropout_annual is None:
            dropout_annual = self.DROPOUT_ANNUAL
        t = np.asarray(t, float)
        admin = np.where(t <= cutoff - accrual, 1.0, np.clip((cutoff - t) / accrual, 0, 1))
        rate = -np.log(1 - dropout_annual) / 12.0 if dropout_annual > 0 else 0.0
        return admin * np.exp(-rate * t)

    def rmst_unit_variance(self, t, S, tau=None, G=None):
        """sigma^2 with Var(RMST_KM) ~ sigma^2/n:  int_0^tau A(t)^2 dLambda(t) / (S(t) G(t)),
        A(t) = int_t^tau S(u) du."""
        if tau is None:
            tau = self.TAU
        if G is None:
            G = self.censor_survival
        m = t <= tau
        tt = np.append(t[m], tau)
        SS = np.append(S[m], np.interp(tau, t, S))
        seg = 0.5 * (SS[1:] + SS[:-1]) * np.diff(tt)
        A = np.concatenate((np.cumsum(seg[::-1])[::-1], [0.0]))
        A_mid, S_mid = (0.5 * (A[1:] + A[:-1]), 0.5 * (SS[1:] + SS[:-1]))
        return float(np.sum(A_mid ** 2 * -np.diff(SS) / (S_mid ** 2 * G(0.5 * (tt[1:] + tt[:-1])))))

    def delta_A(self, eta, zeta, mu=None, d_plus=None, d_minus=None):
        if mu is None:
            mu = self.MU
        if d_plus is None:
            d_plus = self.D_PLUS
        if d_minus is None:
            d_minus = self.D_MINUS
        return (1 - mu) * zeta * d_minus - mu * (1 - eta) * d_plus

    def var_plugin(self, eta, zeta, mu, n_val, n_cell, mu_estimated=True):
        """Var(Delta_hat): validation study (n_val, gold standard) + 4-cell subgroup trial (n_cell each)."""
        comp = {'ROC: sensitivity': (mu * self.D_PLUS) ** 2 * eta * (1 - eta) / (mu * n_val), 'ROC: specificity': ((1 - mu) * self.D_MINUS) ** 2 * zeta * (1 - zeta) / ((1 - mu) * n_val), 'prevalence': (zeta * self.D_MINUS + (1 - eta) * self.D_PLUS) ** 2 * mu * (1 - mu) / n_val if mu_estimated else 0.0, 'survival: + group': (mu * (1 - eta)) ** 2 * (self.S2['A_plus'] + self.S2['E_plus']) / n_cell, 'survival: - group': ((1 - mu) * zeta) ** 2 * (self.S2['A_minus'] + self.S2['E_minus']) / n_cell}
        comp['total'] = sum(comp.values())
        return comp

    def km_rmst(self, time, event, tau=None):
        if tau is None:
            tau = self.TAU
        o = np.argsort(time, kind='mergesort')
        time, event = (time[o], event[o])
        at_risk = time.size - np.arange(time.size)
        S = np.cumprod(np.where(event, 1.0 - 1.0 / at_risk, 1.0))
        tt, SS = (np.concatenate(([0.0], time)), np.concatenate(([1.0], S)))
        keep = tt < tau
        return float(np.sum(SS[keep] * np.diff(np.append(tt[keep], tau))))

    def draw(self, curve, n, rng):
        x = sample_from_curve(self.T, curve, n, rng)
        return apply_censoring(x, rng, accrual=self.ACCRUAL, cutoff=self.HORIZON, dropout_annual=self.DROPOUT_ANNUAL)

    def mc_plugin(self, c, mu, n_val, n_cell, B, rng):
        out = np.empty(B)
        for b in range(B):
            status = rng.uniform(size=n_val) < mu
            x = rng.normal(size=n_val) + self.DPRIME * status
            eta_h, zeta_h, mu_h = (np.mean(x[status] > c), np.mean(x[~status] <= c), status.mean())
            u = {g: self.km_rmst(*self.draw(self.SC[f'S_{g}'], n_cell, rng)) for g in self.GROUPS}
            out[b] = self.delta_A(eta_h, zeta_h, mu_h, u['A_plus'] - u['E_plus'], u['E_minus'] - u['A_minus'])
        return out

    def design_sizes(self, eta, zeta, mu=None):
        """B: strategy RCT, adaptive vs treat-all-A (total n).
           C: test everyone, randomize ONLY test-negatives A vs E (total randomized m, screened N)."""
        if mu is None:
            mu = self.MU
        p_pos, ppv, npv = predictive_values(mu, eta, zeta)
        q = 1 - p_pos
        S_adapt = adaptive_survival_curve(self.SC, eta, zeta, mu)
        S_allA = mu * self.SC['S_A_plus'] + (1 - mu) * self.SC['S_A_minus']
        S_negA = (1 - npv) * self.SC['S_A_plus'] + npv * self.SC['S_A_minus']
        S_negE = (1 - npv) * self.SC['S_E_plus'] + npv * self.SC['S_E_minus']
        D = self.delta_A(eta, zeta, mu)
        if D <= 0 or q <= 0:
            return dict(Delta=D, B_total=np.inf, C_randomized=np.inf, C_screened=np.inf, frac_switched=q, NPV=npv, delta_neg=np.nan)
        vB = self.rmst_unit_variance(self.T, S_adapt) + self.rmst_unit_variance(self.T, S_allA)
        delta_neg = npv * self.D_MINUS - (1 - npv) * self.D_PLUS
        vneg = self.rmst_unit_variance(self.T, S_negA) + self.rmst_unit_variance(self.T, S_negE)
        m = self.K * q ** 2 * (vneg + 0.5 * delta_neg ** 2 * p_pos) / D ** 2
        return dict(Delta=D, B_total=2 * self.K * vB / D ** 2, C_randomized=2 * m, C_screened=2 * m / q, frac_switched=q, NPV=npv, delta_neg=delta_neg)

    def threshold_selection_sim(self, n_val, n_cell, B=500, roc_noise=True, surv_noise=True, seed=5, mu=None):
        """Pick c_hat by maximizing the plug-in Delta(c); report regret and optimism."""
        if mu is None:
            mu = self.MU
        rng = np.random.default_rng(seed)
        grid = np.linspace(-3, 3, 1201)
        d_star = self.opt['gain_opt']
        realized, reported, chosen = ([], [], [])
        for _ in range(B):
            if roc_noise:
                status = rng.uniform(size=n_val) < mu
                x = rng.normal(size=n_val) + self.DPRIME * status
                m1, s1 = (x[status].mean(), x[status].std(ddof=1))
                m0, s0 = (x[~status].mean(), x[~status].std(ddof=1))
            else:
                m1, s1, m0, s0 = (self.DPRIME, 1.0, 0.0, 1.0)
            eta_h, zeta_h = (norm.cdf((m1 - grid) / s1), norm.cdf((grid - m0) / s0))
            u = {g: self.km_rmst(*self.draw(self.SC[f'S_{g}'], n_cell, rng)) for g in self.GROUPS} if surv_noise else self.U
            D_hat = self.delta_A(eta_h, zeta_h, mu, u['A_plus'] - u['E_plus'], u['E_minus'] - u['A_minus'])
            i = int(np.argmax(D_hat))
            realized.append(self.delta_A(*self.binormal(grid[i]), mu))
            reported.append(D_hat[i])
            chosen.append(grid[i])
        realized, reported = (np.array(realized), np.array(reported))
        return dict(n_val=n_val, n_cell=n_cell, roc_noise=roc_noise, surv_noise=surv_noise, regret=d_star - realized.mean(), optimism=reported.mean() - realized.mean(), c_hat_sd=np.std(chosen), p_realized_negative=np.mean(realized < 0))

    def design_P_total_n(self, eta, zeta, mu=None, n_roc_pos=200, n_roc_neg=200):
        if mu is None:
            mu = self.MU
        if self.delta_A(eta, zeta, mu) <= 0:
            return dict(r_star=np.nan, N_survival_only=np.inf, N_with_ROC_floor=np.inf, ROC_share_of_budget=np.nan)
        a2 = (mu * (1 - eta)) ** 2 * (self.S2['A_plus'] + self.S2['E_plus'])
        b2 = ((1 - mu) * zeta) ** 2 * (self.S2['A_minus'] + self.S2['E_minus'])
        r_star = np.sqrt(a2) / (np.sqrt(a2) + np.sqrt(b2))
        v_surv = 2 * (np.sqrt(a2) + np.sqrt(b2)) ** 2
        v_roc = (mu * self.D_PLUS) ** 2 * eta * (1 - eta) / n_roc_pos + ((1 - mu) * self.D_MINUS) ** 2 * zeta * (1 - zeta) / n_roc_neg
        denom = self.delta_A(eta, zeta, mu) ** 2 / self.K - v_roc
        return dict(r_star=r_star, N_survival_only=self.K * v_surv / self.delta_A(eta, zeta, mu) ** 2, N_with_ROC_floor=v_surv / denom if denom > 0 else np.inf, ROC_share_of_budget=v_roc * self.K / self.delta_A(eta, zeta, mu) ** 2)

    def design_P_internal(self, eta, zeta, mu=None):
        """Assay measured on all N trial patients: ROC variance also shrinks as 1/N (no floor)."""
        if mu is None:
            mu = self.MU
        p = self.design_P_total_n(eta, zeta, mu)
        if not np.isfinite(p['N_survival_only']):
            return np.inf
        r = p['r_star']
        a = (mu * self.D_PLUS) ** 2 * eta * (1 - eta)
        b = ((1 - mu) * self.D_MINUS) ** 2 * zeta * (1 - zeta)
        v_roc_int = (a/r if r > 0 else (0.0 if a == 0 else np.inf)) + (b/(1-r) if r < 1 else (0.0 if b == 0 else np.inf))
        return p['N_survival_only'] + self.K * v_roc_int / self.delta_A(eta, zeta, mu) ** 2
