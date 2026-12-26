"""Saturated oil inflow: Vogel's empirical relationship."""
from dataclasses import dataclass
from math import isfinite, sqrt
from .parameters import WellInputs


@dataclass(frozen=True)
class VogelIPR:
    reservoir_pressure_psia: float
    max_oil_rate_stbd: float

    def __post_init__(self):
        if not (isfinite(self.reservoir_pressure_psia) and
                isfinite(self.max_oil_rate_stbd) and
                self.reservoir_pressure_psia > 0 and self.max_oil_rate_stbd > 0):
            raise ValueError("Reservoir pressure and maximum oil rate must be finite and positive.")

    @classmethod
    def from_test(cls, inputs: WellInputs):
        inputs.validate()
        ratio = inputs.test_bottomhole_pressure_psia / inputs.reservoir_pressure_psia
        qmax = inputs.test_oil_rate_stbd / ((1 - ratio) * (1 + 0.8 * ratio))
        return cls(inputs.reservoir_pressure_psia, qmax)

    def oil_rate(self, bottomhole_pressure_psia: float) -> float:
        if not 0 <= bottomhole_pressure_psia <= self.reservoir_pressure_psia:
            raise ValueError("BHP must be between zero and reservoir pressure.")
        ratio = bottomhole_pressure_psia / self.reservoir_pressure_psia
        return self.max_oil_rate_stbd * (1 - ratio) * (1 + 0.8 * ratio)

    def pressure(self, oil_rate_stbd: float) -> float:
        """Analytical inverse of Vogel, using the non-negative pressure root."""
        if not 0 <= oil_rate_stbd <= self.max_oil_rate_stbd:
            raise ValueError("Oil rate must be in [0, qmax].")
        x = oil_rate_stbd / self.max_oil_rate_stbd
        # Rationalized inverse avoids subtracting nearly equal values near qmax.
        return self.reservoir_pressure_psia * (2 * (1 - x)) / (0.2 + sqrt(0.04 + 3.2 * (1 - x)))

    def at_reservoir_pressure(self, new_pressure_psia: float):
        """Sensitivity assumption: hold near-shut-in productivity (1.8 qmax/Pr) fixed."""
        if not isfinite(new_pressure_psia) or new_pressure_psia <= 0:
            raise ValueError("Reservoir pressure must be positive.")
        return VogelIPR(new_pressure_psia, self.max_oil_rate_stbd *
                        new_pressure_psia / self.reservoir_pressure_psia)
