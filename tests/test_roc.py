"""ROC utility checked against closed-form RMST and full strategy evaluations."""
from dataclasses import replace
from io import BytesIO
from pathlib import Path
import sys
import unittest

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.testing import assert_allclose

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from oomami import (
    BinaryBiomarker, BinarySwitchRule, BiomarkerModel, MeasurementNode,
    Population, StateNode, StratifiedSurvival, TreatmentNode, TreatmentSchema,
    WeibullSurvival, binary_schema, evaluate, plot_roc, plot_roc_change, roc_surface,
)
from test_schema import build_example_schema, example_population


class ROCAnalysisTests(unittest.TestCase):
    def setUp(self):
        self.population = Population.binary(.4)
        self.a = StratifiedSurvival({"positive": WeibullSurvival(1, 30),
                                     "negative": WeibullSurvival(1, 10)})
        self.e = StratifiedSurvival({"positive": WeibullSurvival(1, 8),
                                     "negative": WeibullSurvival(1, 25)})
        self.schema = binary_schema(self.a, self.e, BinaryBiomarker(.8, .7))
        self.tau = 48

    def test_paper_formula_and_comparators(self):
        u = lambda scale: scale * (1 - np.exp(-48 / scale))
        all_a = .4 * u(30) + .6 * u(10)
        all_e = .4 * u(8) + .6 * u(25)
        fp, tp = np.meshgrid([0, .15, .7, 1], [0, .3, .8, 1])
        expected = .6 * (1 - fp) * (u(25) - u(10)) - .4 * (1 - tp) * (u(30) - u(8))
        surface = roc_surface(self.schema, self.population, 48, "assay")
        assert_allclose(surface.pragmatic_effect(fp, tp), expected, atol=1e-13)
        self.assertAlmostEqual(surface.reference_rmst, all_a)
        self.assertAlmostEqual(surface.strategy_rmst(.3, .8), evaluate(self.schema, self.population, 48).rmst)
        self.assertAlmostEqual(surface.operating_effect, float(surface.pragmatic_effect(.3, .8)))
        self.assertAlmostEqual(surface.pragmatic_effect(1, 1), 0)
        self.assertAlmostEqual(surface.pragmatic_effect(0, 0), all_e - all_a)
        for comparator, reference in (("negative", all_e), ("best_uniform", max(all_a, all_e))):
            other = roc_surface(self.schema, self.population, 48, "assay", comparator=comparator)
            assert_allclose(other.pragmatic_effect(fp, tp), expected + all_a - reference, atol=1e-13)
        explicit = evaluate(TreatmentSchema(StateNode(self.e), name="all E"), self.population, 48)
        other = roc_surface(self.schema, self.population, 48, "assay", comparator=explicit)
        self.assertEqual(other.reference_label, "all E")
        assert_allclose(other.pragmatic_effect(fp, tp), expected + all_a - all_e, atol=1e-13)

    def test_change_from_current_matches_direct_evaluation_and_cancels_comparator(self):
        current_rmst = evaluate(self.schema, self.population, 48).rmst
        coordinates = ([0, .13, .7, 1], [0, .87, .4, 1])
        surface = roc_surface(self.schema, self.population, 48, "assay")
        expected = []
        for fp, tp in zip(*coordinates):
            changed = binary_schema(self.a, self.e, BinaryBiomarker(tp, 1 - fp))
            expected.append(evaluate(changed, self.population, 48).rmst - current_rmst)
        assert_allclose(surface.pragmatic_effect_change(*coordinates), expected, atol=1e-13)
        self.assertEqual(surface.pragmatic_effect_change(1 - surface.specificity, surface.sensitivity), 0)
        assert_allclose(surface.pragmatic_effect_change(*coordinates),
                        surface.pragmatic_effect(*coordinates) - surface.operating_effect, atol=1e-13)
        reference = evaluate(TreatmentSchema(StateNode(self.e)), self.population, 48)
        for comparator in ("negative", "best_uniform", reference):
            other = roc_surface(self.schema, self.population, 48, "assay", comparator=comparator)
            assert_allclose(other.pragmatic_effect_change(*coordinates), expected, atol=1e-13)

    def test_every_node_in_complex_schema_matches_direct_evaluation(self):
        population = example_population()
        original = build_example_schema()
        baseline = evaluate(original, population, 48).rmst
        for name, node in original.nodes.items():
            if not isinstance(node, MeasurementNode):
                continue
            with self.subTest(node=name):
                surface = roc_surface(original, population, 48, name)
                self.assertAlmostEqual(surface.strategy_rmst(1 - node.model.specificity, node.model.sensitivity), baseline)
                self.assertEqual(surface.pragmatic_effect_change(1 - node.model.specificity, node.model.sensitivity), 0)
                # Rebuild independently and change exactly one bound assay.
                for eta, zeta in ((.13, .91), (.93, .27)):
                    changed = build_example_schema()
                    target = changed.nodes[name]
                    object.__setattr__(target, "model", replace(target.model, sensitivity=eta, specificity=zeta))
                    self.assertAlmostEqual(surface.strategy_rmst(1 - zeta, eta),
                                           evaluate(changed, population, 48).rmst)
                    self.assertAlmostEqual(surface.pragmatic_effect_change(1 - zeta, eta),
                                           evaluate(changed, population, 48).rmst - baseline)
                self.assertIs(original.nodes[name], node)
                self.assertEqual(node.model.sensitivity, .8)
        self.assertEqual(evaluate(original, population, 48).rmst, baseline)

    def test_shared_measurement_reused_history_and_repeated_marker(self):
        def build(eta=.6, zeta=.9):
            a, e = StateNode(self.a), StateNode(self.e)
            repeated = MeasurementNode(BinaryBiomarker(eta, zeta),
                TreatmentNode(BinarySwitchRule(("first", "repeat"), combine="any"),
                              {"positive": a, "negative": e}), name="repeat")
            # Both branches reach the same measurement; its earlier reading
            # remains available to the later rule. Assays share a latent marker.
            first = MeasurementNode(BinaryBiomarker(.8, .7),
                TreatmentNode(BinarySwitchRule(), {"positive": repeated, "negative": repeated}), name="first")
            return TreatmentSchema(first), repeated
        schema, original_node = build()
        surface = roc_surface(schema, self.population, 48, original_node)
        bound = schema.nodes["repeat"]
        self.assertEqual(surface.measurement, "repeat")
        self.assertEqual(roc_surface(schema, self.population, 48, bound).corner_rmsts, surface.corner_rmsts)
        self.assertIs(schema.root.next.branches["positive"], schema.root.next.branches["negative"])
        for eta, zeta in ((0, 1), (.25, .55), (1, 0)):
            changed, _ = build(eta, zeta)
            self.assertAlmostEqual(surface.strategy_rmst(1 - zeta, eta), evaluate(changed, self.population, 48).rmst)
        self.assertEqual(original_node.model, BinaryBiomarker(.6, .9))

    def test_custom_downstream_assay_conditioned_on_selected_reading(self):
        class CopyReading(BiomarkerModel):
            def probabilities(self, stratum, history):
                return {history["first"]: 1.0}
        schema = TreatmentSchema(MeasurementNode(BinaryBiomarker(.8, .7),
            MeasurementNode(CopyReading(),
                TreatmentNode(BinarySwitchRule("copy"), {
                    "positive": StateNode(self.a), "negative": StateNode(self.e)}), name="copy"), name="first"))
        surface = roc_surface(schema, self.population, 48, "first")
        reference = roc_surface(self.schema, self.population, 48, "assay")
        assert_allclose(surface.corner_rmsts, reference.corner_rmsts)
        with self.assertRaisesRegex(ValueError, "BinaryBiomarker"):
            roc_surface(schema, self.population, 48, "copy")

    def test_prevalence_boundaries_and_unreachable_measurement(self):
        for prevalence in (0, 1):
            population = Population.binary(prevalence)
            surface = roc_surface(self.schema, population, 48, "assay")
            self.assertAlmostEqual(surface.strategy_rmst(.3, .8), evaluate(self.schema, population, 48).rmst)
            self.assertTrue(np.isfinite(surface.operating_effect))
        hidden = MeasurementNode(BinaryBiomarker(.8, .7),
            TreatmentNode(BinarySwitchRule(), {
                "positive": StateNode(self.a), "negative": StateNode(self.e)}), name="hidden")
        schema = TreatmentSchema(MeasurementNode(BinaryBiomarker(1, 0),
            TreatmentNode(BinarySwitchRule(), {"positive": StateNode(self.a), "negative": hidden}), name="first"))
        surface = roc_surface(schema, self.population, 48, "hidden")
        assert_allclose(surface.pragmatic_effect([0, .5, 1], [.1, .8, 1]), 0, atol=1e-13)

    def test_binormal_curve_and_optimal_point(self):
        surface = roc_surface(self.schema, self.population, 48, "assay")
        i = np.flatnonzero(surface.curve_fpr == 1 - .7)[0]
        self.assertAlmostEqual(surface.curve_tpr[i], .8)
        assert_allclose(surface.curve_fpr[[0, -1]], [0, 1])
        assert_allclose(surface.curve_tpr[[0, -1]], [0, 1])
        self.assertGreaterEqual(surface.optimum[2], surface.operating_effect - 1e-12)
        self.assertIn("Assumed", surface.curve_label)
        # Compare numerical optimum with the analytic binormal optimum.
        from scipy.stats import norm
        d = norm.ppf(.8) + norm.ppf(.7)
        u = lambda scale: scale * (1 - np.exp(-48 / scale))
        threshold = d / 2 + np.log(.6 * (u(25) - u(10)) / (.4 * (u(30) - u(8)))) / d
        analytic_gain = surface.pragmatic_effect(norm.cdf(-threshold), norm.cdf(d - threshold))
        self.assertAlmostEqual(surface.optimum[2], analytic_gain, delta=1e-4)

    def test_supplied_curve_and_boundary_assays(self):
        schema = binary_schema(self.a, self.e, BinaryBiomarker(1, 1))
        surface = roc_surface(schema, self.population, 48, "assay")
        self.assertIsNone(surface.optimum)
        self.assertTrue(np.isfinite(surface.operating_effect))
        fpr, tpr = np.array([.1, .3, .7]), np.array([.4, .8, .95])
        surface = roc_surface(schema, self.population, 48, "assay", roc=(fpr, tpr))
        assert_allclose(surface.curve_fpr, [0, .1, .3, .7, 1])
        tpr[1] = 0  # Caller arrays are not retained or modified.
        self.assertEqual(surface.curve_tpr[2], .8)
        with self.assertRaises(ValueError):
            surface.curve_tpr[0] = 1
        # With no stratum-specific treatment interaction, all-A is optimal.
        simple = binary_schema(WeibullSurvival(1, 30), WeibullSurvival(1, 8), BinaryBiomarker(.8, .7))
        best = roc_surface(simple, self.population, 48, "assay")
        assert_allclose(best.optimum, [1, 1, 0], atol=1e-12)

    def test_invalid_inputs_and_reference_compatibility(self):
        for roc in (([0, 1], [0]), ([0, np.nan], [0, 1]), ([.4, .2], [.5, .7]),
                    ([0, 1], [1, 0]), ([0, 2], [0, 1]), ([[0, 1]], [[0, 1]]), ([], [])):
            with self.subTest(roc=roc), self.assertRaises(ValueError):
                roc_surface(self.schema, self.population, 48, "assay", roc=roc)
        with self.assertRaises(ValueError):
            roc_surface(self.schema, self.population, 48, "A")
        with self.assertRaises(KeyError):
            roc_surface(self.schema, self.population, 48, "missing")
        with self.assertRaises(ValueError):
            roc_surface(self.schema, self.population, 48, "assay", comparator="invalid")
        for population, tau in ((Population.binary(.3), 48), (self.population, 24)):
            comparator = evaluate(self.schema, population, tau)
            with self.assertRaisesRegex(ValueError, "same population and tau"):
                roc_surface(self.schema, self.population, 48, "assay", comparator=comparator)
        surface = roc_surface(self.schema, self.population, 48, "assay")
        for fp, tp in ((-.1, .8), (.2, 2), (.1, np.nan)):
            with self.assertRaises(ValueError):
                surface.pragmatic_effect(fp, tp)


class ROCPlotTests(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_plot_on_existing_axes_and_export(self):
        schema = binary_schema(WeibullSurvival(1, 20), WeibullSurvival(1, 10), BinaryBiomarker(.8, .6))
        result = roc_surface(schema, Population.binary(.5), 48, "assay")
        fig, ax = plt.subplots()
        self.assertIs(plot_roc(result, ax=ax, resolution=11), ax)
        self.assertEqual(ax.get_xlim(), (0, 1))
        self.assertIn("False positive rate", ax.get_xlabel())
        self.assertIn("all-positive at assay", ax.get_title())
        self.assertEqual(len(fig.axes), 2)
        self.assertIn("RMST gain", fig.axes[1].get_ylabel())
        self.assertTrue(any("Assumed binormal" in line.get_label() for line in ax.lines))
        self.assertTrue(any(line.get_marker() == "*" for line in ax.lines))
        mesh = next(c for c in ax.collections if c.get_gid() == "pragmatic-effect:assay")
        self.assertEqual(mesh.get_clim()[0], -mesh.get_clim()[1])
        output = BytesIO()
        fig.savefig(output, format="svg", bbox_inches="tight")
        self.assertIn(b"<svg", output.getvalue())

    def test_zero_surface_and_boundary_point_render_without_curve(self):
        outcome = StateNode(WeibullSurvival(1, 20))
        schema = TreatmentSchema(MeasurementNode(BinaryBiomarker(1, 0),
            TreatmentNode(BinarySwitchRule(), {"positive": outcome, "negative": outcome})))
        result = roc_surface(schema, Population.binary(.5), 48, "measurement_1")
        ax = plot_roc(result, resolution=5, colorbar=False)
        self.assertEqual(len(ax.figure.axes), 1)
        self.assertFalse(any(line.get_marker() == "*" for line in ax.lines))
        ax.figure.canvas.draw()
        for resolution in (0, 1, 2.5, True):
            with self.assertRaises(ValueError):
                plot_roc(result, resolution=resolution)

    def test_change_plot_centers_puor_on_exact_white_at_off_grid_current(self):
        a = StratifiedSurvival({"positive": WeibullSurvival(1, 30), "negative": WeibullSurvival(1, 10)})
        e = StratifiedSurvival({"positive": WeibullSurvival(1, 8), "negative": WeibullSurvival(1, 25)})
        schema = binary_schema(a, e, BinaryBiomarker(.823, .617))
        result = roc_surface(schema, Population.binary(.4), 48, "assay", comparator="negative")
        fig, ax = plt.subplots()
        self.assertIs(plot_roc_change(result, ax=ax, resolution=7), ax)
        mesh = next(c for c in ax.collections if c.get_gid() == "pragmatic-effect-change:assay")
        self.assertEqual(mesh.cmap.name, "PuOr_r")
        self.assertEqual(mesh.get_clim()[0], -mesh.get_clim()[1])
        coordinates = mesh.get_coordinates()
        values = np.asarray(mesh.get_array()).reshape(coordinates.shape[:2])
        current = ((coordinates[..., 0] == 1 - .617) & (coordinates[..., 1] == .823))
        self.assertEqual(np.count_nonzero(current), 1)
        self.assertEqual(float(values[current][0]), 0)
        assert_allclose(mesh.cmap(mesh.norm(values[current][0])), [1, 1, 1, 1], atol=0)
        assert_allclose(values, result.pragmatic_effect_change(coordinates[..., 0], coordinates[..., 1]))
        self.assertLess(values.min(), 0)
        self.assertGreater(values.max(), 0)
        current_line = next(line for line in ax.lines if line.get_label().startswith("Current"))
        self.assertEqual(current_line.get_markerfacecolor(), "white")
        self.assertEqual(current_line.get_label(), "Current (change +0)")
        star = next(line for line in ax.lines if line.get_marker() == "*")
        self.assertIn(f"change {result.optimum[2] - result.operating_effect:+.3g}", star.get_label())
        self.assertIn("vs current", ax.get_title())
        self.assertIn("vs current", fig.axes[1].get_ylabel())
        output = BytesIO()
        fig.savefig(output, format="svg", bbox_inches="tight")
        self.assertIn(b"<svg", output.getvalue())

    def test_change_plot_zero_surface_boundary_and_validation(self):
        outcome = StateNode(WeibullSurvival(1, 20))
        schema = TreatmentSchema(MeasurementNode(BinaryBiomarker(1, 0),
            TreatmentNode(BinarySwitchRule(), {"positive": outcome, "negative": outcome})))
        result = roc_surface(schema, Population.binary(.5), 48, "measurement_1")
        ax = plot_roc_change(result, resolution=3, colorbar=False)
        ax.figure.canvas.draw()
        self.assertEqual(len(ax.figure.axes), 1)
        self.assertFalse(any(line.get_marker() == "*" for line in ax.lines))
        mesh = ax.collections[0]
        assert_allclose(mesh.get_array(), 0, atol=0)
        assert_allclose(mesh.cmap(mesh.norm(0)), [1, 1, 1, 1], atol=0)
        for resolution in (1, True, 2.5):
            with self.assertRaises(ValueError):
                plot_roc_change(result, resolution=resolution)
        with self.assertRaises(TypeError):
            plot_roc_change(schema)


if __name__ == "__main__":
    unittest.main()
