"""Immutable settings for the priority simulation study."""
from dataclasses import dataclass
@dataclass(frozen=True)
class DesignConfig:
    # Saved fitted values displayed in the source notebook (rounded there).
    shape_a: float = 0.534
    scale_a: float = 33.963

    mu_decomposition: float = 0.50
    mu_target: float = 0.50
    median_a_plus: float = 28.0
    median_e_population: float = 12.0
    median_e_plus: float = 7.0

    sensitivity_stated: float = 0.80
    specificity_stated: float = 0.60

    horizon: float = 57.0
    tau: float = 48.0
    accrual: float = 18.0
    dropout_annual: float = 0.10

    n_roc_positive: int = 200
    n_roc_negative: int = 200
    alpha_two_sided: float = 0.05
    power: float = 0.80

    def __post_init__(self):
        if not 0 < self.mu_decomposition < 1 or not 0 < self.mu_target < 1:
            raise ValueError("Study prevalences must lie strictly between 0 and 1.")
        if min(self.shape_a, self.scale_a, self.median_a_plus, self.median_e_population, self.median_e_plus) <= 0:
            raise ValueError("Shapes, scales and medians must be positive.")
        if not 0 < self.tau <= self.horizon or not 0 < self.accrual <= self.horizon:
            raise ValueError("Require 0 < tau <= horizon and 0 < accrual <= horizon.")
        if not 0 <= self.dropout_annual < 1:
            raise ValueError("Annual dropout must lie in [0, 1).")
        if not 0 < self.sensitivity_stated < 1 or not 0 < self.specificity_stated < 1:
            raise ValueError("Binormal operating-point probabilities must lie strictly between 0 and 1.")
        if min(self.n_roc_positive, self.n_roc_negative) < 2:
            raise ValueError("Each assay-validation group requires at least two observations.")
        if not 0 < self.alpha_two_sided < 1 or not 0.5 < self.power < 1:
            raise ValueError("Require alpha in (0, 1) and power in (0.5, 1).")
