"""Schema-local defaults, explicit names, and reuse of unnamed nodes."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from oomami import (
    BinaryBiomarker, BinarySwitchRule, MeasurementNode, Population, StateNode,
    Stratum, TreatmentNode, TreatmentSchema, WeibullSurvival, evaluate,
)


class NodeNamingTests(unittest.TestCase):
    def make_schema(self, positive=None, negative=None):
        return TreatmentSchema(MeasurementNode(BinaryBiomarker(.8, .6),
            TreatmentNode(BinarySwitchRule(), {
                "positive": positive if positive is not None else StateNode(WeibullSurvival(1, 20)),
                "negative": negative if negative is not None else StateNode(WeibullSurvival(1, 10)),
            })))

    def test_defaults_support_analysis_and_repeat_deterministically(self):
        schema = self.make_schema()
        self.assertEqual(list(schema.nodes), ["measurement_1", "treatment_1", "state_1", "state_2"])
        self.assertEqual(list(schema.nodes), list(self.make_schema().nodes))
        result = evaluate(schema, Population.binary(.5), 48)
        self.assertEqual(set(result.outcomes), {"state_1", "state_2"})
        self.assertAlmostEqual(result.outcomes["state_1"].route_probability, .6)
        self.assertGreater(result.compare_outcomes("state_1", "state_2").delta_rmst, 0)

    def test_reserve_explicit_names_before_allocating_any_defaults(self):
        for prefix in ("state", "measurement", "treatment"):
            with self.subTest(prefix=prefix):
                explicit = StateNode(WeibullSurvival(1, 10), name=f"{prefix}_1")
                schema = self.make_schema(negative=explicit)
                self.assertEqual(schema.name_of(explicit), f"{prefix}_1")
                self.assertIn(f"{prefix}_2", schema.nodes)
                self.assertEqual(len(schema.nodes), 4)

    def test_shared_node_is_named_and_bound_once(self):
        shared = StateNode(WeibullSurvival(1, 20))
        schema = self.make_schema(shared, shared)
        children = schema.root.next.branches
        self.assertIs(children["positive"], children["negative"])
        self.assertEqual(schema.name_of(shared), "state_1")
        self.assertEqual(schema.name_of(children["positive"]), "state_1")
        self.assertEqual(len(schema.nodes), 3)
        result = evaluate(schema, Population.binary(.5), 48)
        self.assertEqual(result.outcomes["state_1"].route_probability, 1)

    def test_reuse_across_schemas_does_not_rename_existing_graph(self):
        shared = StateNode(WeibullSurvival(1, 20))
        first = TreatmentSchema(shared)
        second = self.make_schema(shared, StateNode(WeibullSurvival(1, 10), name="state_1"))
        self.assertIsNone(shared.name)
        self.assertEqual(first.name_of(shared), "state_1")
        self.assertEqual(second.name_of(shared), "state_2")
        self.assertEqual(list(first.nodes), ["state_1"])
        first.validate()
        second.validate()

    def test_duplicate_explicit_names_are_rejected_across_node_types(self):
        outcome = StateNode(WeibullSurvival(1, 20), name="same")
        root = MeasurementNode(BinaryBiomarker(.8, .6), outcome, name="same")
        with self.assertRaisesRegex(ValueError, "Duplicate node name"):
            TreatmentSchema(root)

    def test_invalid_explicit_names_and_unnamed_cycles_are_rejected(self):
        for name in ("", False, 12):
            with self.subTest(name=name), self.assertRaises(ValueError):
                TreatmentSchema(StateNode(WeibullSurvival(1, 20), name=name))
        cycle = StateNode(WeibullSurvival(1, 20, stop=6))
        object.__setattr__(cycle, "next", cycle)
        with self.assertRaisesRegex(ValueError, "cycle"):
            TreatmentSchema(cycle)

    def test_implicit_rule_uses_latest_measurement_on_route(self):
        states = {"positive": StateNode(WeibullSurvival(1, 20)),
                  "negative": StateNode(WeibullSurvival(1, 10))}
        schema = TreatmentSchema(MeasurementNode(BinaryBiomarker(1, 1, marker="first"),
            MeasurementNode(BinaryBiomarker(1, 1, marker="last"), TreatmentNode(BinarySwitchRule(), states))))
        population = Population((Stratum(1, {"first": True, "last": False}, name="patient"),))
        result = evaluate(schema, population, 48)
        self.assertEqual(result.outcomes["state_1"].route_probability, 0)
        self.assertEqual(result.outcomes["state_2"].route_probability, 1)

    def test_implicit_rule_requires_a_measurement_on_every_route(self):
        outcome = StateNode(WeibullSurvival(1, 20))
        with self.assertRaisesRegex(ValueError, "preceding measurement"):
            TreatmentSchema(TreatmentNode(BinarySwitchRule(), {"positive": outcome, "negative": outcome}))


class BiomarkerAndPopulationNamingTests(unittest.TestCase):
    def test_default_assay_matches_default_binary_population(self):
        assay = BinaryBiomarker(.8, .6)
        population = Population.binary(.4)
        self.assertEqual(assay.marker, "marker_1")
        self.assertAlmostEqual(assay.probabilities(population.strata[0], {})[True], .8)
        self.assertAlmostEqual(assay.probabilities(population.strata[1], {})[True], .4)
        self.assertEqual(BinaryBiomarker(.8, .6, marker=None), assay)

    def test_explicit_marker_selects_its_status_and_can_be_remeasured(self):
        stratum = Stratum(1, {"marker_1": False, "HER2": True})
        self.assertAlmostEqual(BinaryBiomarker(.8, .6).probabilities(stratum, {})[True], .4)
        explicit = BinaryBiomarker(.8, .6, marker="HER2")
        self.assertAlmostEqual(explicit.probabilities(stratum, {})[True], .8)
        self.assertAlmostEqual(explicit.probabilities(stratum, {"previous": False})[True], .8)
        named_population = Population.binary(.5, marker="HER2")
        self.assertAlmostEqual(explicit.probabilities(named_population.strata[0], {})[True], .8)

    def test_marker_mismatch_and_invalid_names_raise_clear_errors(self):
        with self.assertRaisesRegex(ValueError, "missing from stratum"):
            BinaryBiomarker(.8, .6).probabilities(Stratum(1, {"HER2": True}), {})
        for name in ("", 12, False):
            with self.subTest(name=name):
                with self.assertRaises(ValueError): BinaryBiomarker(.8, .6, marker=name)
                with self.assertRaises(ValueError): Population.binary(.5, marker=name)
                with self.assertRaises(ValueError): Stratum(1, True, name=name)

    def test_population_reserves_explicit_names_and_keeps_inputs_unchanged(self):
        shared = Stratum(.4, True)
        first = Population((shared, Stratum(.6, False)))
        second = Population((shared, Stratum(.6, False, name="stratum_1")))
        self.assertEqual([s.name for s in first.strata], ["stratum_1", "stratum_2"])
        self.assertEqual([s.name for s in second.strata], ["stratum_2", "stratum_1"])
        self.assertIsNone(shared.name)
        self.assertEqual(first.name_of(shared), "stratum_1")
        self.assertEqual(second.name_of(shared), "stratum_2")
        self.assertEqual(first.name_of(first.strata[0]), "stratum_1")
        with self.assertRaises(KeyError): first.name_of(Stratum(.4, True))

    def test_population_rejects_duplicate_names_and_repeated_definitions(self):
        with self.assertRaises(ValueError):
            Population((Stratum(.4, True, name="same"), Stratum(.6, False, name="same")))
        repeated = Stratum(.5, True)
        with self.assertRaises(ValueError): Population((repeated, repeated))

    def test_fully_unnamed_population_runs_through_schema_analysis(self):
        population = Population((Stratum(.4, True), Stratum(.6, False)))
        schema = TreatmentSchema(MeasurementNode(BinaryBiomarker(.8, .6),
            TreatmentNode(BinarySwitchRule(), {
                "positive": StateNode(WeibullSurvival(1, 20)),
                "negative": StateNode(WeibullSurvival(1, 10)),
            })))
        result = evaluate(schema, population, 48)
        self.assertAlmostEqual(result.outcomes["state_1"].route_probability, .4 * .8 + .6 * .4)
        # Separately built unnamed populations retain structural equality.
        self.assertEqual(population, Population((Stratum(.4, True), Stratum(.6, False))))


if __name__ == "__main__":
    unittest.main()
