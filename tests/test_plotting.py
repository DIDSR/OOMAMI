"""Render schema diagrams without a GUI, including shared graph nodes."""
from io import BytesIO
from pathlib import Path
import sys
import unittest

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from oomami import (
    BinaryBiomarker, BinarySwitchRule, MeasurementNode, StateNode, TreatmentNode,
    TreatmentSchema, WeibullSurvival, binary_schema, plot,
)
from test_schema import build_example_schema


class SchemaPlotTests(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_default_names_are_used_in_diagram_labels(self):
        schema = TreatmentSchema(MeasurementNode(BinaryBiomarker(.8, .6),
            TreatmentNode(BinarySwitchRule(), {
                "positive": StateNode(WeibullSurvival(1, 20)),
                "negative": StateNode(WeibullSurvival(1, 10)),
            })))
        ax = plot(schema, details=False)
        self.assertEqual(ax.get_title(loc="left"), "Therapy Schema")
        labels = {text.get_text() for text in ax.texts}
        self.assertTrue(set(schema.nodes) <= labels)
        ax.figure.canvas.draw()

    def test_simple_schema_shapes_and_branch_labels(self):
        schema = binary_schema(WeibullSurvival(1, 20), WeibullSurvival(1, 10),
                               BinaryBiomarker(.8, .6))
        ax = plot(schema)
        self.assertEqual(sum(isinstance(p, FancyBboxPatch) for p in ax.patches), 2)
        self.assertEqual(sum(isinstance(p, Polygon) for p in ax.patches), 1)
        self.assertEqual(sum(isinstance(p, Circle) for p in ax.patches), 1)
        self.assertEqual(sum(isinstance(p, FancyArrowPatch) for p in ax.patches), 3)
        labels = {t.get_text() for t in ax.texts}
        self.assertTrue({"positive", "negative"} <= labels)
        self.assertEqual(ax.get_title(loc="left"), "Therapy Schema")
        ax.figure.canvas.draw()

    def test_large_tree_on_existing_axes_and_svg_export(self):
        schema = build_example_schema()
        fig, ax = plt.subplots(figsize=(20, 8))
        self.assertIs(plot(schema, ax=ax, details=False), ax)
        drawn = [p.get_gid()[5:] for p in ax.patches if p.get_gid().startswith("node:")]
        self.assertEqual(set(drawn), set(schema.nodes))
        self.assertEqual(len(drawn), len(schema.nodes))
        output = BytesIO()
        fig.savefig(output, format="svg", bbox_inches="tight")
        self.assertIn(b"<svg", output.getvalue())
        self.assertEqual(set(schema.outcomes), {"outcome1", "outcome3+", "outcome3-", "outcome4+", "outcome4-"})

    def test_shared_outcome_stays_right_of_both_parents(self):
        shared = StateNode(WeibullSurvival(1, 20), name="shared")
        other = StateNode(WeibullSurvival(1, 10), name="other")
        later = MeasurementNode(BinaryBiomarker(.9, .7, marker="marker_2"),
            TreatmentNode(BinarySwitchRule("second"), {
                "positive": shared, "negative": other}, name="later-rule"), name="second")
        schema = TreatmentSchema(MeasurementNode(BinaryBiomarker(.8, .6),
            TreatmentNode(BinarySwitchRule("first"), {
                "positive": shared, "negative": later}, name="first-rule"), name="first"))
        ax = plot(schema)
        labels = {text.get_gid(): text for text in ax.texts if text.get_gid()}
        x = lambda name: labels[f"label:{name}"].get_position()[0]
        self.assertGreater(x("shared"), x("first-rule"))
        self.assertGreater(x("shared"), x("later-rule"))
        self.assertEqual(sum(p.get_gid() == "node:shared" for p in ax.patches), 1)
        ax.figure.canvas.draw()

    def test_two_outcomes_to_same_outcome_keep_both_edges(self):
        outcome = StateNode(WeibullSurvival(1, 20), name="shared")
        schema = TreatmentSchema(MeasurementNode(BinaryBiomarker(.8, .6),
            TreatmentNode(BinarySwitchRule("assay", positive="A", negative="E"), {
                "A": outcome, "E": outcome}, name="rule"), name="assay"))
        ax = plot(schema)
        labels = {t.get_text() for t in ax.texts}
        self.assertTrue({"positive (A)", "negative (E)"} <= labels)
        self.assertEqual(sum(isinstance(p, FancyArrowPatch) for p in ax.patches), 3)
        ax.figure.canvas.draw()


if __name__ == "__main__":
    unittest.main()
