"""Synthetic case inputs. Field units at the interface, SI within the VLP."""
from dataclasses import dataclass
from math import isfinite

PSI_TO_PA = 6894.757293168
FT_TO_M = 0.3048
IN_TO_M = 0.0254
BBL_TO_M3 = 0.158987294928
SCF_TO_M3 = 0.028316846592
SECONDS_PER_DAY = 86400
G = 9.80665
STANDARD_PRESSURE_PA = 14.7 * PSI_TO_PA
STANDARD_TEMPERATURE_K = (60 - 32) * 5 / 9 + 273.15


@dataclass(frozen=True)
class WellInputs:
    reservoir_pressure_psia: float = 3000.0
    bubble_point_psia: float = 3200.0
    test_oil_rate_stbd: float = 800.0
    test_bottomhole_pressure_psia: float = 1800.0
    tubing_length_ft: float = 5000.0
    tubing_id_in: float = 2.441
    roughness_in: float = 0.0006
    wellhead_pressure_psia: float = 150.0
    wellhead_temperature_f: float = 80.0
    bottomhole_temperature_f: float = 180.0
    water_cut: float = 0.20  # stock-tank water / stock-tank total liquid
    producing_gor_scf_stb: float = 750.0
    bubble_point_rs_scf_stb: float = 500.0
    oil_specific_gravity: float = 0.85
    water_specific_gravity: float = 1.03
    gas_specific_gravity: float = 0.70
    oil_fvf: float = 1.20
    water_fvf: float = 1.02
    oil_viscosity_cp: float = 5.0
    water_viscosity_cp: float = 1.0
    gas_viscosity_cp: float = 0.015
    gas_z_factor: float = 0.90
    surface_tension_n_m: float = 0.025
    segments: int = 100

    def validate(self):
        for name, value in vars(self).items():
            if not isfinite(value):
                raise ValueError(f"{name} must be finite.")
        positive = (
            "reservoir_pressure_psia", "bubble_point_psia", "test_oil_rate_stbd",
            "tubing_length_ft", "tubing_id_in", "wellhead_pressure_psia",
            "oil_specific_gravity", "water_specific_gravity", "gas_specific_gravity",
            "oil_fvf", "water_fvf", "oil_viscosity_cp", "water_viscosity_cp",
            "gas_viscosity_cp", "gas_z_factor", "surface_tension_n_m",
        )
        for name in positive:
            if getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive.")
        if not 0 < self.test_bottomhole_pressure_psia < self.reservoir_pressure_psia:
            raise ValueError("Test BHP must be between zero and reservoir pressure.")
        if self.reservoir_pressure_psia > self.bubble_point_psia:
            raise ValueError("This project uses saturated Vogel IPR (Pr <= Pb).")
        if not 0 <= self.water_cut < 1:
            raise ValueError("Water cut must be in [0, 1).")
        if self.bubble_point_rs_scf_stb < 0 or self.producing_gor_scf_stb < self.bubble_point_rs_scf_stb:
            raise ValueError("Require producing GOR >= assumed bubble-point Rs >= 0.")
        if not 0 <= self.roughness_in < self.tubing_id_in:
            raise ValueError("Invalid tubing roughness.")
        if min(self.wellhead_temperature_f, self.bottomhole_temperature_f) <= -459.67:
            raise ValueError("Absolute temperature must be positive.")
        if not isinstance(self.segments, int) or self.segments < 2:
            raise ValueError("Use at least two integer tubing segments.")
