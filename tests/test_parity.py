"""Compare numerical behavior to independent executions of the archived sources."""
import ast, json, pathlib, sys, types, unittest
import numpy as np
import pandas as pd
from numpy.testing import assert_allclose
from pandas.testing import assert_frame_equal
from adaptmark import DesignConfig, DesignStudy, TrialDesign
from adaptmark import assay, scenarios, simulation, historical, models, survival
from adaptmark.data import data_path
from adaptmark.digitization import digitize, rmst

ROOT=pathlib.Path(__file__).resolve().parents[1]
def code_cells(name):
    return [''.join(c['source']) for c in json.loads((ROOT/'notebooks/originals'/name).read_text())['cells'] if c['cell_type']=='code']
def namespace(name):
    m=types.ModuleType(name); sys.modules[name]=m
    exec('from __future__ import annotations\nfrom dataclasses import dataclass\nfrom pathlib import Path\nfrom typing import Dict, Iterable, Callable\nimport warnings, math\nimport numpy as np\nimport pandas as pd\nfrom scipy.optimize import minimize, minimize_scalar, brentq\nfrom scipy.stats import norm\nTRAPEZOID = getattr(np, "trapezoid", None) or np.trapz',m.__dict__)
    return m.__dict__
def load_defs(code,ns):
    code='\n'.join(l for l in code.splitlines() if not l.startswith('%'))
    t=ast.parse(code); t.body=[n for n in t.body if isinstance(n,(ast.FunctionDef,ast.ClassDef))]
    exec(compile(t,'original-functions','exec'),ns)

class NotebookParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pres=namespace('_reference_presentation'); p=code_cells('presentation.ipynb')
        load_defs('\n'.join(p[1:7]),cls.pres)
        data=cls.pres['load_digitized_km'](data_path('km_PIK3CA_wildtype_steps.csv'))
        arm=data[data.arm=='abemaciclib+fulvestrant']
        cls.fit=cls.pres['fit_historical_weibull'](arm.time_months,arm.pfs_frac,16.9)
        cls.sc=cls.pres['build_scenario'](.5,cls.fit.shape,cls.fit.scale,28,12,7,57)
        cls.prio=namespace('_reference_priorities')
        first=code_cells('priorities.ipynb')[0]
        first='\n'.join(l for l in first.splitlines() if not l.startswith('from __future__') and not l.startswith('from IPython'))
        exec(first,cls.prio)
        cls.study=DesignStudy()

    def test_historical_fit_and_curves(self):
        data=historical.load_digitized_km(data_path('km_PIK3CA_wildtype_steps.csv')); d=data[data.arm=='abemaciclib+fulvestrant']
        fit=historical.fit_historical_weibull(d.time_months,d.pfs_frac,16.9)
        assert_allclose([fit.shape,fit.scale],[self.fit.shape,self.fit.scale],rtol=1e-12)
        sc=scenarios.build_scenario(.5,fit.shape,fit.scale,28,12,7,57)
        for k in ('S_A_plus','S_A_minus','S_E_plus','S_E_minus'):assert_allclose(sc[k],self.sc[k],rtol=1e-12)

    def test_roc_and_prevalence(self):
        for mu in (.05,.5,.95):
            a=self.pres['roc_gain'](self.sc,48,.8,.6,mu_target=mu); b=assay.roc_gain(self.sc,48,.8,.6,mu_target=mu)
            for k in ('gain_opt','eta_opt','zeta_opt','gain_opt_vs_best_uniform','threshold_opt'):assert_allclose(a[k],b[k],rtol=1e-12)
        old=self.sc['S_A_minus'].copy(); scenarios.target_population_survival_curves(self.sc,.8); assert_allclose(old,self.sc['S_A_minus'])

    def test_seeded_cohort(self):
        kwargs=dict(censor=True)
        a=self.pres['run_cohort'](self.sc,600,7,28,12,7,self.fit.scale,**kwargs)
        b=simulation.run_cohort(self.sc,600,7,28,12,7,self.fit.scale,**kwargs)
        for k in a:assert_allclose(a[k],b[k],rtol=1e-12)

    def test_priority_baseline(self):
        assert_allclose(list(self.study.true_rmst.values()),list(self.prio['TRUE_RMST'].values()),rtol=1e-12)
        assert_allclose([self.study.threshold,self.study.delta],[self.prio['C_OPT_TRUE'],self.prio['DELTA_OPT_TRUE']],rtol=1e-12)

    def test_priority_variance_constants(self):
        assert_frame_equal(self.study.estimate_variance_constants(n_large=3000,seed=3),self.prio['estimate_variance_constants'](n_large=3000,seed=3))

    def test_priority_bootstrap(self):
        a=self.study.simulate_roc_bootstrap(n_boot=20,seed=3); b=self.prio['simulate_roc_bootstrap'](n_boot=20,seed=3)
        for k in a:assert_allclose(a[k],b[k],rtol=1e-12)

    def test_priority_coverage(self):
        kwargs=dict(total_ns=(400,600),enrolled_positive_fractions=(.5,),reps=8,seed=2)
        assert_frame_equal(self.study.run_coverage_simulation(**kwargs),self.prio['run_coverage_simulation'](**kwargs),rtol=1e-12)

    def test_bcp_designs(self):
        ns=dict(self.pres); ns.update(baseline_scenario=self.sc,MU_TARGET_BASELINE=.5,SENSITIVITY=.8,SPECIFICITY=.6,TAU=48,HORIZON=57,ACCRUAL=18,DROPOUT_ANNUAL=.1)
        cs=code_cells('adapt_original.ipynb'); exec(cs[20],ns)
        load_defs(cs[23]+'\n'+cs[24],ns)
        design=TrialDesign(self.sc)
        for eta,zeta in ((.8,.6),(.9,.5)):
            for fn in ('design_sizes','design_P_total_n'):
                a=ns[fn](eta,zeta); b=getattr(design,fn)(eta,zeta)
                for key in a:assert_allclose(a[key],b[key],rtol=1e-12)
            assert_allclose(ns['design_P_internal'](eta,zeta),design.design_P_internal(eta,zeta),rtol=1e-12)

    def test_digitization_all_pixels(self):
        from PIL import Image
        from scipy.ndimage import distance_transform_edt
        cs=code_cells('checkmate057.ipynb'); ns=namespace('_reference_digitization')
        ns['distance_transform_edt']=distance_transform_edt; exec(cs[2],ns); load_defs(cs[3]+'\n'+cs[7],ns)
        # Preserve the original notebook's arithmetic RGB mean, not PIL luminance.
        rgb=np.asarray(Image.open(data_path('checkmate057.png')).convert('RGB'))
        gray=rgb.mean(axis=2)
        result=digitize()
        for key,guide in ns['guides'].items():
            d=ns['trace_curve'](gray,guide,ns['panels'][key.split('_')[0]],ns['flat_segments'].get(key,()),**ns['SETTINGS'])
            assert_frame_equal(d,result[key]); assert_allclose(ns['rmst'](d),rmst(result[key]),rtol=1e-12)

class ScientificBehavior(unittest.TestCase):
    def test_independent_studies(self):
        a=DesignStudy(); original=a.true_rmst.copy(); b=DesignStudy(DesignConfig(median_a_plus=26,mu_target=.7))
        self.assertEqual(a.true_rmst,original); self.assertNotEqual(a.true_rmst,b.true_rmst)
        self.assertNotEqual(a.delta,b.delta)

    def test_unsupported_rmst(self):
        from adaptmark.design import km_rmst_greenwood
        result=km_rmst_greenwood(np.array([1,2]),np.array([True,False]),3)
        self.assertFalse(result[2]); self.assertTrue(np.isnan(result[0]))

    def test_nonpositive_benefit(self):
        from adaptmark.design import required_n_for_power
        self.assertTrue(np.isinf(required_n_for_power(-1,100)))

    def test_perfect_assay_design_is_finite(self):
        d=TrialDesign(scenarios.build_scenario(.5,.534,33.963,28,12,7,57))
        self.assertTrue(np.isfinite(d.design_P_total_n(1,1)['N_survival_only']))
        self.assertTrue(np.isfinite(d.design_P_internal(1,1)))

    def test_toxicity_bounds(self):
        from adaptmark.design import quality_adjusted_cell_utility
        with self.assertRaises(ValueError):quality_adjusted_cell_utility(10,11,.5)

    def test_known_km_and_step_rmst(self):
        from adaptmark.design import km_rmst_greenwood
        r,v,ok=km_rmst_greenwood(np.array([1,2,3,4]),np.array([1,1,1,1]),4)
        self.assertTrue(ok); self.assertAlmostEqual(r,2.5); self.assertGreaterEqual(v,0)

    def test_bad_configuration(self):
        for kw in [dict(mu_decomposition=1),dict(tau=100),dict(dropout_annual=1)]:
            with self.assertRaises(ValueError):DesignConfig(**kw)

    def test_no_silent_curve_extrapolation(self):
        with self.assertRaises(ValueError):survival.rmst_from_curve(np.array([0,1]),np.array([1,.5]),2)

    def test_mixture_identity_and_boundaries(self):
        sc=scenarios.build_scenario(.5,.534,33.963,28,12,7,57)
        assert_allclose(sc['mu']*sc['S_A_plus']+(1-sc['mu'])*sc['S_A_minus'],sc['S_A_data'])
        for eta,zeta,key in [(1,0,'S_all_A'),(0,1,'S_all_E')]:
            actual=scenarios.adaptive_survival_curve(sc,eta,zeta,.7)
            assert_allclose(actual,scenarios.target_population_survival_curves(sc,.7)[key])

if __name__=='__main__':unittest.main()
