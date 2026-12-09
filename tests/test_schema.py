"""Executable schema example and independent numerical/structural checks.

Run from the repo root after ``python -m pip install -e .``:
    python -m unittest discover -s tests -p test_schema.py -v

Or run this file directly to print the five-outcome example's RMST comparisons:
    python tests/test_schema.py
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from pathlib import Path
import sys
import unittest

import numpy as np
from numpy.testing import assert_allclose

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
TRAPEZOID = getattr(np, "trapezoid", None) or np.trapz

from oomami import (
    BiomarkerModel, BinaryBiomarker, BinarySwitchRule, MeasurementNode, Population,
    OutcomeResult, StateNode, StratifiedSurvival, Stratum, TabulatedSurvival,
    TreatmentModel, TreatmentNode, TreatmentSchema, WeibullSurvival, binary_schema,
    compare_strategies, evaluate,
)


def build_example_schema():
    """The diagram's topology: assays 0/1, then 2, then branch-specific 3/4.

    Every treatment rule is binary. The first rule combines assays 0 and 1;
    subsequent rules use assays 2, 3, and 4 individually.
    State intervals are 0..6, 6..12, and 12..infinity.
    """
    def state(name, scale, start=0, stop=np.inf, next_node=None):
        # Treatment benefit depends on the joint latent marker configuration.
        models = {s.name: WeibullSurvival(1.15, scale * (1.3 if s.biomarkers["b0"] else .8),
                                         start=start, stop=stop)
                  for s in example_population().strata}
        return StateNode(StratifiedSurvival(models), next_node, name=name)

    def measure(index, next_node):
        return MeasurementNode(BinaryBiomarker(.8, .7, marker=f"b{index}"), next_node, name=f"assay{index}")

    end_3 = measure(3, TreatmentNode(BinarySwitchRule("assay3"), {
        "positive": state("outcome3+", 32, start=12),
        "negative": state("outcome3-", 15, start=12),
    }, name="rule3"))
    end_4 = measure(4, TreatmentNode(BinarySwitchRule("assay4"), {
        "positive": state("outcome4+", 24, start=12),
        "negative": state("outcome4-", 11, start=12),
    }, name="rule4"))
    middle = measure(2, TreatmentNode(BinarySwitchRule("assay2"), {
        "positive": state("middle3", 23, start=6, stop=12, next_node=end_3),
        "negative": state("middle4", 19, start=6, stop=12, next_node=end_4),
    }, name="rule2"))
    root = measure(0, measure(1, TreatmentNode(BinarySwitchRule(("assay0", "assay1")), {
        "positive": state("outcome1", 27),
        "negative": state("initial", 20, stop=6, next_node=middle),
    }, name="rule1")))
    return TreatmentSchema(root, "five-outcome strategy")


def example_population():
    """Correlated markers: all five are true together or all false together."""
    return Population((Stratum(.4, {f"b{i}": True for i in range(5)}, name="positive"),
                       Stratum(.6, {f"b{i}": False for i in range(5)}, name="negative")))


class SchemaAnalysisTests(unittest.TestCase):
    def test_five_outcome_tree_and_all_comparisons(self):
        schema, population = build_example_schema(), example_population()
        result = evaluate(schema, population, 48)
        self.assertEqual(set(result.outcomes), {"outcome1", "outcome3+", "outcome3-", "outcome4+", "outcome4-"})
        self.assertEqual(len(result.pairwise()), 10)
        self.assertAlmostEqual(sum(x.route_probability for x in result.outcomes.values()), 1)
        self.assertAlmostEqual(sum(x.rmst_contribution for x in result.outcomes.values()), result.rmst)
        self.assertGreater(result.compare_outcomes("outcome3+", "outcome3-").delta_rmst, 0)
        self.assertGreater(result.compare_outcomes("outcome3+", "outcome3-", metric="remaining_rmst").delta_rmst, 0)
        for comparison in result.pairwise():
            reverse = result.compare_outcomes(comparison.right, comparison.left)
            self.assertAlmostEqual(comparison.delta_rmst, -reverse.delta_rmst)
        grid = np.linspace(0, 48, 10001)
        curve = result.survival(grid)
        self.assertEqual(curve[0], 1)
        self.assertTrue(np.all(np.diff(curve) <= 0))
        assert_allclose(TRAPEZOID(curve, grid), result.rmst, atol=2e-6)
        self.assertTrue(0 <= result.survival(10) <= 1)
        for name, outcome in result.outcomes.items():
            self.assertLessEqual(outcome.reach_probability, outcome.route_probability)
            assert_allclose(TRAPEZOID(result.survival(grid, outcome=name), grid), outcome.path_rmst, atol=2e-6)

    def test_binary_mixture_by_hand(self):
        a = StratifiedSurvival({"positive": WeibullSurvival(1, 30), "negative": WeibullSurvival(1, 10)})
        e = StratifiedSurvival({"positive": WeibullSurvival(1, 8), "negative": WeibullSurvival(1, 25)})
        population = Population.binary(.4)
        result = evaluate(binary_schema(a, e, BinaryBiomarker(.8, .7)), population, 48)
        self.assertIsInstance(result.outcomes["A"], OutcomeResult)
        u = lambda scale: scale * (1 - np.exp(-48 / scale))
        expected_a = .4 * .8 * u(30) + .6 * .3 * u(10)
        expected_e = .4 * .2 * u(8) + .6 * .7 * u(25)
        self.assertAlmostEqual(result.rmst, expected_a + expected_e)
        self.assertAlmostEqual(result.outcomes["A"].path_rmst, expected_a / .5)
        self.assertAlmostEqual(result.outcomes["E"].path_rmst, expected_e / .5)
        self.assertAlmostEqual(result.compare_outcomes("A", "E").delta_rmst, (expected_a - expected_e) / .5)
        self.assertAlmostEqual(result.outcomes["A"].remaining_rmst, result.outcomes["A"].path_rmst)

    def test_sequential_survival_and_survivor_selection(self):
        # All patients share one treatment outcome. Frailer patients are less
        # likely to survive its entry time and have less remaining RMST.
        prior = StratifiedSurvival({"positive": WeibullSurvival(1, 5, stop=6),
                                    "negative": WeibullSurvival(1, 20, stop=6)})
        final = StratifiedSurvival({"positive": WeibullSurvival(1, 10, start=6),
                                    "negative": WeibullSurvival(1, 30, start=6)})
        schema = TreatmentSchema(StateNode(prior, StateNode(final, name="final"), name="initial"))
        result = evaluate(schema, Population.binary(.5), 24)
        reach = .5 * np.exp(-6 / 5) + .5 * np.exp(-6 / 20)
        post = .5 * np.exp(-6 / 5) * 10 * (1 - np.exp(-18 / 10))
        post += .5 * np.exp(-6 / 20) * 30 * (1 - np.exp(-18 / 30))
        pre = .5 * 5 * (1 - np.exp(-6 / 5)) + .5 * 20 * (1 - np.exp(-6 / 20))
        self.assertAlmostEqual(result.rmst, pre + post)
        self.assertAlmostEqual(result.outcomes["final"].reach_probability, reach)
        self.assertAlmostEqual(result.outcomes["final"].remaining_rmst, post / reach)
        assert_allclose(result.survival([0, 6, 24]), [1, reach,
            .5 * np.exp(-6 / 5 - 18 / 10) + .5 * np.exp(-6 / 20 - 18 / 30)])

    def test_shared_outcome_subtree(self):
        shared = StateNode(WeibullSurvival(1, 20), name="shared")
        schema = TreatmentSchema(MeasurementNode(BinaryBiomarker(.8, .7),
            TreatmentNode(BinarySwitchRule("test"), {"positive": shared, "negative": shared}, name="rule"), name="test"))
        result = evaluate(schema, Population.binary(.4), 48)
        self.assertEqual(len(result.outcomes), 1)
        self.assertAlmostEqual(result.outcomes["shared"].route_probability, 1)
        self.assertAlmostEqual(result.rmst, 20 * (1 - np.exp(-48 / 20)))

    def test_zero_probability_outcomes_and_prevalence_boundaries(self):
        for prevalence, eta, zeta in product((0, .5, 1), (0, 1), (0, 1)):
            with self.subTest(prevalence=prevalence, sensitivity=eta, specificity=zeta):
                result = evaluate(binary_schema(WeibullSurvival(1, 20), WeibullSurvival(1, 10),
                    BinaryBiomarker(eta, zeta)), Population.binary(prevalence), 24)
                p_a = prevalence * eta + (1 - prevalence) * (1 - zeta)
                expected = p_a * 20 * (1 - np.exp(-24 / 20)) + (1 - p_a) * 10 * (1 - np.exp(-24 / 10))
                self.assertAlmostEqual(result.rmst, expected)
                if p_a in (0, 1):
                    name = "A" if p_a == 0 else "E"
                    self.assertTrue(np.isnan(result.outcomes[name].path_rmst))
                    self.assertEqual(result.outcomes[name].rmst_contribution, 0)
                    with self.assertRaises(ValueError):
                        result.compare_outcomes("A", "E")
                    with self.assertRaises(ValueError):
                        result.survival([0, 1], outcome=name)

    def test_custom_rule_uses_multiple_measurements(self):
        @dataclass(frozen=True)
        class BothPositive(TreatmentModel):
            @property
            def measurements(self): return ("test0", "test1")
            @property
            def branches(self): return ("both", "other")
            def choose(self, history):
                return "both" if history["test0"] and history["test1"] else "other"

        tree = MeasurementNode(BinaryBiomarker(.8, .7, marker="b0"),
            MeasurementNode(BinaryBiomarker(.6, .9, marker="b1"),
                TreatmentNode(BothPositive(), {
                    "both": StateNode(WeibullSurvival(1, 20), name="A"),
                    "other": StateNode(WeibullSurvival(1, 10), name="E")}, name="rule"), name="test1"), name="test0")
        result = evaluate(TreatmentSchema(tree), example_population(), 24)
        self.assertAlmostEqual(result.outcomes["A"].route_probability, .4 * .8 * .6 + .6 * .3 * .1)

    def test_binary_rule_combines_and_reuses_readings(self):
        for combine, expected in (("all", .4 * .8 * .6 + .6 * .3 * .1),
                                  ("any", .4 * (1 - .2 * .4) + .6 * (1 - .7 * .9))):
            a, e = StateNode(WeibullSurvival(1, 20), name="A"), StateNode(WeibullSurvival(1, 10), name="E")
            # A second rule reuses assay0 instead of measuring it again.
            later = TreatmentNode(BinarySwitchRule("test0"), {"positive": a, "negative": e}, name="later")
            tree = MeasurementNode(BinaryBiomarker(.8, .7, marker="b0"),
                MeasurementNode(BinaryBiomarker(.6, .9, marker="b1"),
                    TreatmentNode(BinarySwitchRule(("test0", "test1"), combine=combine), {
                        "positive": later, "negative": e}, name="rule"), name="test1"), name="test0")
            result = evaluate(TreatmentSchema(tree), example_population(), 24)
            # For 'any', the later rule additionally requires test0 positive.
            expected_a = expected if combine == "all" else .4 * .8 + .6 * .3
            self.assertAlmostEqual(result.outcomes["A"].route_probability, expected_a)

    def test_custom_assay_conditions_on_history(self):
        class CorrelatedAssay(BiomarkerModel):
            marker = "b1"

            def probabilities(self, stratum, history):
                # Distinct biomarkers with perfectly correlated assay errors.
                previous_error = history["test0"] != stratum.biomarkers["b0"]
                reading = stratum.biomarkers[self.marker] != previous_error
                return {reading: 1.0}

        tree = MeasurementNode(BinaryBiomarker(.8, .7, marker="b0"),
            MeasurementNode(CorrelatedAssay(),
                TreatmentNode(BinarySwitchRule("test1"), {
                    "positive": StateNode(WeibullSurvival(1, 20), name="A"),
                    "negative": StateNode(WeibullSurvival(1, 10), name="E")}, name="rule"), name="test1"), name="test0")
        result = evaluate(TreatmentSchema(tree), example_population(), 24)
        self.assertAlmostEqual(result.outcomes["A"].route_probability, .4 * .8 + .6 * .3)


class PopulationReweightingTests(unittest.TestCase):
    def test_fixed_curves_and_target_prevalence_sweep(self):
        from scipy.special import gamma, gammainc

        alpha = StratifiedSurvival({"positive": WeibullSurvival(.8, 32),
                                    "negative": WeibullSurvival(1.2, 11)})
        beta = StratifiedSurvival({"positive": WeibullSurvival(1.4, 9),
                                   "negative": WeibullSurvival(.9, 25)})
        schema = TreatmentSchema(MeasurementNode(BinaryBiomarker(.8, .6, marker="response"),
            TreatmentNode(BinarySwitchRule("assay", positive="alpha", negative="beta"), {
                "alpha": StateNode(alpha, name="therapy-alpha"),
                "beta": StateNode(beta, name="therapy-beta")}, name="choose"), name="assay"), name="adaptive")
        all_alpha = TreatmentSchema(StateNode(alpha, name="therapy-alpha"), name="all-alpha")
        all_beta = TreatmentSchema(StateNode(beta, name="therapy-beta"), name="all-beta")
        tau, eta, zeta = 48, .8, .6
        grid = np.linspace(0, tau, 101)
        curves = {(therapy, stratum): model.survival(grid).copy()
                  for therapy, state in (("alpha", alpha), ("beta", beta))
                  for stratum, model in state.models.items()}

        # Independent closed-form integrals, rather than notebook execution.
        u = {(therapy, stratum): model.scale / model.shape * gamma(1 / model.shape)
             * gammainc(1 / model.shape, (tau / model.scale) ** model.shape)
             for therapy, state in (("alpha", alpha), ("beta", beta))
             for stratum, model in state.models.items()}
        for prevalence in (0, .05, .5, .95, 1):
            population = Population.binary(prevalence, marker="response")
            adaptive = evaluate(schema, population, tau)
            a, b = evaluate(all_alpha, population, tau), evaluate(all_beta, population, tau)
            expected = prevalence * (eta * u["alpha", "positive"] + (1 - eta) * u["beta", "positive"])
            expected += (1 - prevalence) * ((1 - zeta) * u["alpha", "negative"] + zeta * u["beta", "negative"])
            expected_a = prevalence * u["alpha", "positive"] + (1 - prevalence) * u["alpha", "negative"]
            expected_b = prevalence * u["beta", "positive"] + (1 - prevalence) * u["beta", "negative"]
            self.assertAlmostEqual(adaptive.rmst, expected, places=9)
            self.assertAlmostEqual(a.rmst, expected_a, places=9)
            self.assertAlmostEqual(b.rmst, expected_b, places=9)
            self.assertAlmostEqual(compare_strategies(adaptive, a).delta_rmst, expected - expected_a, places=9)
            self.assertAlmostEqual(compare_strategies(adaptive, b).delta_rmst, expected - expected_b, places=9)
            expected_curve = prevalence * (eta * curves["alpha", "positive"] + (1 - eta) * curves["beta", "positive"])
            expected_curve += (1 - prevalence) * ((1 - zeta) * curves["alpha", "negative"] + zeta * curves["beta", "negative"])
            assert_allclose(adaptive.survival(grid), expected_curve, atol=1e-14)
        for therapy, state in (("alpha", alpha), ("beta", beta)):
            for stratum, model in state.models.items():
                assert_allclose(model.survival(grid), curves[therapy, stratum])


class ModelAndValidationTests(unittest.TestCase):
    def test_weibull_and_time_origin(self):
        model = WeibullSurvival.from_median(20, .7)
        self.assertAlmostEqual(float(model.survival(20)), .5)
        absolute = WeibullSurvival(2, 10, start=6, stop=24)
        reset = WeibullSurvival(2, 10, start=6, stop=24, origin=6)
        self.assertEqual(absolute.survival(6), 1)
        self.assertAlmostEqual(absolute.survival(12), np.exp(.36 - 1.44))
        self.assertAlmostEqual(reset.survival(12), np.exp(-.36))
        self.assertEqual(model.rmst(0), 0)

    def test_tabulated_and_residual_curves(self):
        curve = TabulatedSurvival([0, 1, 2], [1, .8, .5])
        self.assertAlmostEqual(curve.rmst(1.5), .9 + .5 * (.8 + .65) / 2)
        grid = np.linspace(0, 30, 1001)
        aggregate = WeibullSurvival(1, 20)
        positive = WeibullSurvival(1, 25)
        residual = TabulatedSurvival.from_mixture(aggregate, positive, .3, grid)
        assert_allclose(.3 * positive.survival(grid) + .7 * residual.survival(grid), aggregate.survival(grid))
        with self.assertRaises(ValueError):
            TabulatedSurvival.from_mixture(aggregate, WeibullSurvival(1, 100), .9, grid)

    def test_invalid_models(self):
        for kwargs in ({"shape": 0, "scale": 1}, {"shape": 1, "scale": np.nan},
                       {"shape": 1, "scale": 1, "stop": 0}, {"shape": 1, "scale": 1, "origin": 2}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                WeibullSurvival(**kwargs)
        for values in ([1, 1.1, .5], [1, .3, .5], [1, .8, np.nan]):
            with self.assertRaises(ValueError): TabulatedSurvival([0, 1, 2], values)
        for prevalence in (-.1, 1.1, np.nan):
            with self.assertRaises(ValueError): Population.binary(prevalence)
        with self.assertRaises(ValueError): BinaryBiomarker(np.nan, .8, marker="x")
        with self.assertRaises(ValueError): Population((Stratum(.2, {}, name="x"),))

    def test_invalid_schema_and_support(self):
        outcome = StateNode(WeibullSurvival(1, 10), name="outcome")
        for root in (
            TreatmentNode(BinarySwitchRule("missing"), {"positive": outcome, "negative": outcome}, name="rule"),
            MeasurementNode(BinaryBiomarker(.8, .7),
                TreatmentNode(BinarySwitchRule("assay"), {"positive": outcome}, name="rule"), name="assay"),
            StateNode(WeibullSurvival(1, 10, stop=6), StateNode(WeibullSurvival(1, 10, start=7), name="bad"), name="initial"),
            StateNode(WeibullSurvival(1, 10), outcome, name="initial"),
            MeasurementNode(BinaryBiomarker(.8, .7), outcome, name="outcome"),
        ):
            with self.subTest(root=root.name), self.assertRaises(ValueError): TreatmentSchema(root)
        cycle = StateNode(WeibullSurvival(1, 10, stop=1), name="cycle")
        object.__setattr__(cycle, "next", cycle)
        with self.assertRaisesRegex(ValueError, "cycle"): TreatmentSchema(cycle)
        finite = TreatmentSchema(StateNode(WeibullSurvival(1, 10, stop=12), name="finite"))
        for tau in (-1, 13, np.nan):
            with self.assertRaises(ValueError): evaluate(finite, Population.binary(.5), tau)
        a = evaluate(finite, Population.binary(.5), 12)
        b = evaluate(finite, Population.binary(.6), 12)
        with self.assertRaises(ValueError): compare_strategies(a, b)
        with self.assertRaises(ValueError): a.survival([13])
        with self.assertRaises(ValueError): a.compare_outcomes("finite", "finite", metric="bad")
        with self.assertRaises(ValueError): a.pairwise(metric="bad")
        self.assertEqual(evaluate(finite, Population.binary(.5), 0).rmst, 0)


if __name__ == "__main__":
    analysis = evaluate(build_example_schema(), example_population(), tau=48)
    print(f"Strategy RMST(48): {analysis.rmst:.4f}")
    for outcome in analysis.outcomes.values():
        print(f"{outcome.name:8s} route={outcome.route_probability:.4f} reach={outcome.reach_probability:.4f} "
              f"path RMST={outcome.path_rmst:.4f} remaining RMST={outcome.remaining_rmst:.4f}")
    for comparison in analysis.pairwise():
        print(f"{comparison.left} - {comparison.right}: delta RMST = {comparison.delta_rmst:+.4f}")
    unittest.main()
