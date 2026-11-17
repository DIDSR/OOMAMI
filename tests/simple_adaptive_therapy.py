"""A simple adaptive therapy with one measurement, one binary rule, two possible treatments.

Run from the repository root: python tests/simple_adaptive_therapy.py

    biomarker measurement -> binary switching rule
                               positive -> stay on A
                               negative -> switch to E

compare adaptive RMST against treat-all A and E.

"""
from pathlib import Path
import sys

# Allow running directly without installing the package first.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from oomami import (
    BinaryBiomarker, BinarySwitchRule, MeasurementNode, Population, StateNode,
    StratifiedSurvival, TreatmentNode, TreatmentSchema, WeibullSurvival,
    compare_strategies, evaluate,
)


def main():
    # 1. Inputs: times in months; true marker-positive prevalence is 50%.
    tau = 48
    population = Population.binary(prevalence=0.5)
    biomarker = BinaryBiomarker("marker", sensitivity=0.8, specificity=0.6)

    # A works better in true positives; E works better in true negatives.
    # Each treatment therefore needs a curve for each TRUE marker status.
    treatment_a = StratifiedSurvival({
        "positive": WeibullSurvival.from_median(28, shape=0.7),
        "negative": WeibullSurvival.from_median(9, shape=0.7),
    })
    treatment_e = StratifiedSurvival({
        "positive": WeibullSurvival.from_median(7, shape=0.7),
        "negative": WeibullSurvival.from_median(18, shape=0.7),
    })

    # 2. Assemble the tree explicitly. Rules use the OBSERVED assay result.
    leaf_a = StateNode("A", treatment_a)
    leaf_e = StateNode("E", treatment_e)
    rule = BinarySwitchRule("assay", positive="A", negative="E")
    switch = TreatmentNode("switch", rule, {"A": leaf_a, "E": leaf_e})
    measurement = MeasurementNode("assay", biomarker, next=switch)
    adaptive_schema = TreatmentSchema(measurement, name="adaptive")

    # 3. Evaluate the adaptive strategy and the two uniform comparators.
    # Keep the same population and subgroup curves for all three strategies.
    adaptive = evaluate(adaptive_schema, population, tau)
    all_a = evaluate(TreatmentSchema(leaf_a, name="all-A"), population, tau)
    all_e = evaluate(TreatmentSchema(leaf_e, name="all-E"), population, tau)

    print("Schema: assay -> switch -> A (positive) / E (negative)")
    print(f"RMST through {tau} months:")
    print(f"  Adaptive:               {adaptive.rmst:8.3f}")
    print(f"  Treat all A:            {all_a.rmst:8.3f}")
    print(f"  Treat all E:            {all_e.rmst:8.3f}")
    print("Delta RMST (months):")
    print(f"  Adaptive - all A:       {compare_strategies(adaptive, all_a).delta_rmst:+8.3f}")
    print(f"  Adaptive - all E:       {compare_strategies(adaptive, all_e).delta_rmst:+8.3f}")
    print(f"  Adaptive - best uniform:{adaptive.rmst - max(all_a.rmst, all_e.rmst):+8.3f}")

    # Leaf RMSTs describe the selected assay-positive/negative populations.
    print("Conditional leaf RMST (months):")
    for name, leaf in adaptive.leaves.items():
        print(f"  {name}: {leaf.path_rmst:.3f}  (population fraction: {leaf.route_probability:.1%})")
    print(f"  A leaf - E leaf: {adaptive.compare_leaves('A', 'E').delta_rmst:+.3f}")


if __name__ == "__main__":
    main()
