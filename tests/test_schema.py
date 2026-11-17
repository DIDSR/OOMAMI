"""Executable schema example and independent numerical/structural checks.

Run from the repo root after ``python -m pip install -e .``:
    python -m unittest discover -s tests -p test_schema.py -v

Or run this file directly to print the five-leaf example's RMST comparisons:
    python tests/test_schema.py
"""
from __future__ import annotations

import ast
from dataclasses import dataclass
from itertools import product
import json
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
    PresentationModel, StateNode, StratifiedSurvival, Stratum, TabulatedSurvival,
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
        return StateNode(name, StratifiedSurvival(models), next_node)

    def measure(index, next_node):
        return MeasurementNode(f"assay{index}", BinaryBiomarker(f"b{index}", .8, .7), next_node)

    end_3 = measure(3, TreatmentNode("rule3", BinarySwitchRule("assay3"), {
        "positive": state("leaf3+", 32, start=12),
        "negative": state("leaf3-", 15, start=12),
    }))
    end_4 = measure(4, TreatmentNode("rule4", BinarySwitchRule("assay4"), {
        "positive": state("leaf4+", 24, start=12),
        "negative": state("leaf4-", 11, start=12),
    }))
    middle = measure(2, TreatmentNode("rule2", BinarySwitchRule("assay2"), {
        "positive": state("middle3", 23, start=6, stop=12, next_node=end_3),
        "negative": state("middle4", 19, start=6, stop=12, next_node=end_4),
    }))
    root = measure(0, measure(1, TreatmentNode("rule1", BinarySwitchRule(("assay0", "assay1")), {
        "positive": state("leaf1", 27),
        "negative": state("initial", 20, stop=6, next_node=middle),
    })))
    return TreatmentSchema(root, "five-leaf strategy")


def example_population():
    """Correlated markers: all five are true together or all false together."""
    return Population((Stratum("positive", .4, {f"b{i}": True for i in range(5)}),
                       Stratum("negative", .6, {f"b{i}": False for i in range(5)})))


class SchemaAnalysisTests(unittest.TestCase):
    def test_five_leaf_tree_and_all_comparisons(self):
        schema, population = build_example_schema(), example_population()
        result = evaluate(schema, population, 48)
        self.assertEqual(set(result.leaves), {"leaf1", "leaf3+", "leaf3-", "leaf4+", "leaf4-"})
        self.assertEqual(len(result.pairwise()), 10)
        self.assertAlmostEqual(sum(x.route_probability for x in result.leaves.values()), 1)
        self.assertAlmostEqual(sum(x.rmst_contribution for x in result.leaves.values()), result.rmst)
        self.assertGreater(result.compare_leaves("leaf3+", "leaf3-").delta_rmst, 0)
        self.assertGreater(result.compare_leaves("leaf3+", "leaf3-", metric="remaining_rmst").delta_rmst, 0)
        for comparison in result.pairwise():
            reverse = result.compare_leaves(comparison.right, comparison.left)
            self.assertAlmostEqual(comparison.delta_rmst, -reverse.delta_rmst)
        grid = np.linspace(0, 48, 10001)
        curve = result.survival(grid)
        self.assertEqual(curve[0], 1)
        self.assertTrue(np.all(np.diff(curve) <= 0))
        assert_allclose(TRAPEZOID(curve, grid), result.rmst, atol=2e-6)
        self.assertTrue(0 <= result.survival(10) <= 1)
        for name, leaf in result.leaves.items():
            self.assertLessEqual(leaf.reach_probability, leaf.route_probability)
            assert_allclose(TRAPEZOID(result.survival(grid, leaf=name), grid), leaf.path_rmst, atol=2e-6)

    def test_binary_mixture_by_hand(self):
        a = StratifiedSurvival({"positive": WeibullSurvival(1, 30), "negative": WeibullSurvival(1, 10)})
        e = StratifiedSurvival({"positive": WeibullSurvival(1, 8), "negative": WeibullSurvival(1, 25)})
        population = Population.binary(.4)
        result = evaluate(binary_schema(a, e, BinaryBiomarker("marker", .8, .7)), population, 48)
        u = lambda scale: scale * (1 - np.exp(-48 / scale))
        expected_a = .4 * .8 * u(30) + .6 * .3 * u(10)
        expected_e = .4 * .2 * u(8) + .6 * .7 * u(25)
        self.assertAlmostEqual(result.rmst, expected_a + expected_e)
        self.assertAlmostEqual(result.leaves["A"].path_rmst, expected_a / .5)
        self.assertAlmostEqual(result.leaves["E"].path_rmst, expected_e / .5)
        self.assertAlmostEqual(result.compare_leaves("A", "E").delta_rmst, (expected_a - expected_e) / .5)
        self.assertAlmostEqual(result.leaves["A"].remaining_rmst, result.leaves["A"].path_rmst)

    def test_sequential_survival_and_survivor_selection(self):
        # All patients share one terminal state. Frailer patients are less
        # likely to survive its entry time and have less remaining RMST.
        prior = StratifiedSurvival({"positive": WeibullSurvival(1, 5, stop=6),
                                    "negative": WeibullSurvival(1, 20, stop=6)})
        final = StratifiedSurvival({"positive": WeibullSurvival(1, 10, start=6),
                                    "negative": WeibullSurvival(1, 30, start=6)})
        schema = TreatmentSchema(StateNode("initial", prior, StateNode("final", final)))
        result = evaluate(schema, Population.binary(.5), 24)
        reach = .5 * np.exp(-6 / 5) + .5 * np.exp(-6 / 20)
        post = .5 * np.exp(-6 / 5) * 10 * (1 - np.exp(-18 / 10))
        post += .5 * np.exp(-6 / 20) * 30 * (1 - np.exp(-18 / 30))
        pre = .5 * 5 * (1 - np.exp(-6 / 5)) + .5 * 20 * (1 - np.exp(-6 / 20))
        self.assertAlmostEqual(result.rmst, pre + post)
        self.assertAlmostEqual(result.leaves["final"].reach_probability, reach)
        self.assertAlmostEqual(result.leaves["final"].remaining_rmst, post / reach)
        assert_allclose(result.survival([0, 6, 24]), [1, reach,
            .5 * np.exp(-6 / 5 - 18 / 10) + .5 * np.exp(-6 / 20 - 18 / 30)])

    def test_shared_leaf_subtree(self):
        shared = StateNode("shared", WeibullSurvival(1, 20))
        schema = TreatmentSchema(MeasurementNode("test", BinaryBiomarker("marker", .8, .7),
            TreatmentNode("rule", BinarySwitchRule("test"), {"positive": shared, "negative": shared})))
        result = evaluate(schema, Population.binary(.4), 48)
        self.assertEqual(len(result.leaves), 1)
        self.assertAlmostEqual(result.leaves["shared"].route_probability, 1)
        self.assertAlmostEqual(result.rmst, 20 * (1 - np.exp(-48 / 20)))

    def test_zero_probability_leaves_and_prevalence_boundaries(self):
        for prevalence, eta, zeta in product((0, .5, 1), (0, 1), (0, 1)):
            with self.subTest(prevalence=prevalence, sensitivity=eta, specificity=zeta):
                result = evaluate(binary_schema(WeibullSurvival(1, 20), WeibullSurvival(1, 10),
                    BinaryBiomarker("marker", eta, zeta)), Population.binary(prevalence), 24)
                p_a = prevalence * eta + (1 - prevalence) * (1 - zeta)
                expected = p_a * 20 * (1 - np.exp(-24 / 20)) + (1 - p_a) * 10 * (1 - np.exp(-24 / 10))
                self.assertAlmostEqual(result.rmst, expected)
                if p_a in (0, 1):
                    name = "A" if p_a == 0 else "E"
                    self.assertTrue(np.isnan(result.leaves[name].path_rmst))
                    self.assertEqual(result.leaves[name].rmst_contribution, 0)
                    with self.assertRaises(ValueError):
                        result.compare_leaves("A", "E")
                    with self.assertRaises(ValueError):
                        result.survival([0, 1], leaf=name)

    def test_custom_rule_uses_multiple_measurements(self):
        @dataclass(frozen=True)
        class BothPositive(TreatmentModel):
            @property
            def measurements(self): return ("test0", "test1")
            @property
            def branches(self): return ("both", "other")
            def choose(self, history):
                return "both" if history["test0"] and history["test1"] else "other"

        tree = MeasurementNode("test0", BinaryBiomarker("marker", .8, .7),
            MeasurementNode("test1", BinaryBiomarker("marker", .6, .9),
                TreatmentNode("rule", BothPositive(), {
                    "both": StateNode("A", WeibullSurvival(1, 20)),
                    "other": StateNode("E", WeibullSurvival(1, 10))})))
        result = evaluate(TreatmentSchema(tree), Population.binary(.4), 24)
        self.assertAlmostEqual(result.leaves["A"].route_probability, .4 * .8 * .6 + .6 * .3 * .1)

    def test_binary_rule_combines_and_reuses_readings(self):
        for combine, expected in (("all", .4 * .8 * .6 + .6 * .3 * .1),
                                  ("any", .4 * (1 - .2 * .4) + .6 * (1 - .7 * .9))):
            a, e = StateNode("A", WeibullSurvival(1, 20)), StateNode("E", WeibullSurvival(1, 10))
            # A second rule reuses assay0 instead of measuring it again.
            later = TreatmentNode("later", BinarySwitchRule("test0"), {"positive": a, "negative": e})
            tree = MeasurementNode("test0", BinaryBiomarker("marker", .8, .7),
                MeasurementNode("test1", BinaryBiomarker("marker", .6, .9),
                    TreatmentNode("rule", BinarySwitchRule(("test0", "test1"), combine=combine), {
                        "positive": later, "negative": e})))
            result = evaluate(TreatmentSchema(tree), Population.binary(.4), 24)
            # For 'any', the later rule additionally requires test0 positive.
            expected_a = expected if combine == "all" else .4 * .8 + .6 * .3
            self.assertAlmostEqual(result.leaves["A"].route_probability, expected_a)

    def test_custom_assay_conditions_on_history(self):
        class CopyPrevious(BiomarkerModel):
            def probabilities(self, stratum, history):
                return {history["test0"]: 1.0}

        tree = MeasurementNode("test0", BinaryBiomarker("marker", .8, .7),
            MeasurementNode("test1", CopyPrevious(),
                TreatmentNode("rule", BinarySwitchRule("test1"), {
                    "positive": StateNode("A", WeibullSurvival(1, 20)),
                    "negative": StateNode("E", WeibullSurvival(1, 10))})))
        result = evaluate(TreatmentSchema(tree), Population.binary(.4), 24)
        self.assertAlmostEqual(result.leaves["A"].route_probability, .4 * .8 + .6 * .3)


class NotebookParityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Extract definitions only: no notebook plots, writes, or simulations.
        notebook = json.loads((ROOT / "notebooks/originals/presentation.ipynb").read_text(encoding="utf-8"))
        names = {"weibull_survival", "scale_from_median", "build_scenario", "rmst_from_curve"}
        definitions = {}
        for cell in notebook["cells"]:
            if cell["cell_type"] != "code":
                continue
            code = "\n".join(line for line in "".join(cell["source"]).splitlines() if not line.startswith("%"))
            for definition in ast.parse(code).body:
                if isinstance(definition, ast.FunctionDef) and definition.name in names:
                    definitions[definition.name] = definition
        cls.reference = {"np": np, "TRAPEZOID": getattr(np, "trapezoid", None) or np.trapz}
        exec(compile(ast.Module(body=list(definitions.values()), type_ignores=[]), "notebook-definitions", "exec"), cls.reference)
        cls.scenario = cls.reference["build_scenario"](.5, .534, 33.963, 28, 12, 7, 57)

    def test_fixed_curves_and_target_prevalence_sweep(self):
        model = PresentationModel.from_scenario(self.scenario)
        original = self.scenario["S_A_minus"].copy()
        tau, eta, zeta = 48, .8, .6
        u = {key: self.reference["rmst_from_curve"](self.scenario["t"], self.scenario[key], tau)
             for key in ("S_A_plus", "S_A_minus", "S_E_plus", "S_E_minus")}
        for prevalence in (0, .05, .5, .95, 1):
            population = model.population(prevalence)
            adaptive = evaluate(model.adaptive(eta, zeta), population, tau)
            a, e = (evaluate(model.uniform(treatment), population, tau) for treatment in ("A", "E"))
            expected = prevalence * (eta * u["S_A_plus"] + (1 - eta) * u["S_E_plus"])
            expected += (1 - prevalence) * ((1 - zeta) * u["S_A_minus"] + zeta * u["S_E_minus"])
            expected_a = prevalence * u["S_A_plus"] + (1 - prevalence) * u["S_A_minus"]
            expected_e = prevalence * u["S_E_plus"] + (1 - prevalence) * u["S_E_minus"]
            self.assertAlmostEqual(adaptive.rmst, expected, places=11)
            self.assertAlmostEqual(a.rmst, expected_a, places=11)
            self.assertAlmostEqual(e.rmst, expected_e, places=11)
            self.assertAlmostEqual(compare_strategies(adaptive, a).delta_rmst, expected - expected_a, places=11)
            self.assertAlmostEqual(compare_strategies(adaptive, e).delta_rmst, expected - expected_e, places=11)
            t = self.scenario["t"]
            mask = t <= tau
            expected_curve = prevalence * (eta * self.scenario["S_A_plus"] + (1 - eta) * self.scenario["S_E_plus"])
            expected_curve += (1 - prevalence) * ((1 - zeta) * self.scenario["S_A_minus"] + zeta * self.scenario["S_E_minus"])
            assert_allclose(adaptive.survival(t[mask]), expected_curve[mask], atol=1e-14)
        assert_allclose(self.scenario["S_A_minus"], original)
        self.assertEqual(model.decomposition_prevalence, .5)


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
        with self.assertRaises(ValueError): BinaryBiomarker("x", np.nan, .8)
        with self.assertRaises(ValueError): Population((Stratum("x", .2, {}),))

    def test_invalid_schema_and_support(self):
        leaf = StateNode("leaf", WeibullSurvival(1, 10))
        for root in (
            TreatmentNode("rule", BinarySwitchRule("missing"), {"positive": leaf, "negative": leaf}),
            MeasurementNode("assay", BinaryBiomarker("marker", .8, .7),
                TreatmentNode("rule", BinarySwitchRule("assay"), {"positive": leaf})),
            StateNode("initial", WeibullSurvival(1, 10, stop=6), StateNode("bad", WeibullSurvival(1, 10, start=7))),
            StateNode("initial", WeibullSurvival(1, 10), leaf),
            MeasurementNode("leaf", BinaryBiomarker("marker", .8, .7), leaf),
        ):
            with self.subTest(root=root.name), self.assertRaises(ValueError): TreatmentSchema(root)
        cycle = StateNode("cycle", WeibullSurvival(1, 10, stop=1))
        object.__setattr__(cycle, "next", cycle)
        with self.assertRaisesRegex(ValueError, "cycle"): TreatmentSchema(cycle)
        finite = TreatmentSchema(StateNode("finite", WeibullSurvival(1, 10, stop=12)))
        for tau in (-1, 13, np.nan):
            with self.assertRaises(ValueError): evaluate(finite, Population.binary(.5), tau)
        a = evaluate(finite, Population.binary(.5), 12)
        b = evaluate(finite, Population.binary(.6), 12)
        with self.assertRaises(ValueError): compare_strategies(a, b)
        with self.assertRaises(ValueError): a.survival([13])
        with self.assertRaises(ValueError): a.compare_leaves("finite", "finite", metric="bad")
        with self.assertRaises(ValueError): a.pairwise(metric="bad")
        self.assertEqual(evaluate(finite, Population.binary(.5), 0).rmst, 0)


if __name__ == "__main__":
    analysis = evaluate(build_example_schema(), example_population(), tau=48)
    print(f"Strategy RMST(48): {analysis.rmst:.4f}")
    for leaf in analysis.leaves.values():
        print(f"{leaf.name:8s} route={leaf.route_probability:.4f} reach={leaf.reach_probability:.4f} "
              f"path RMST={leaf.path_rmst:.4f} remaining RMST={leaf.remaining_rmst:.4f}")
    for comparison in analysis.pairwise():
        print(f"{comparison.left} - {comparison.right}: delta RMST = {comparison.delta_rmst:+.4f}")
    unittest.main()
