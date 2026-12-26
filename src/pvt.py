"""Simple black-oil-style phase-volume bookkeeping; not a calibrated PVT model."""
from dataclasses import dataclass
from math import isfinite
from .parameters import (
    WellInputs, PSI_TO_PA, BBL_TO_M3, SCF_TO_M3, SECONDS_PER_DAY,
    STANDARD_PRESSURE_PA, STANDARD_TEMPERATURE_K,
)


@dataclass(frozen=True)
class PhaseProperties:
    liquid_rate_m3_s: float
    gas_rate_m3_s: float
    liquid_density_kg_m3: float
    gas_density_kg_m3: float
    liquid_viscosity_pa_s: float
    gas_viscosity_pa_s: float
    surface_tension_n_m: float
    dissolved_gor_scf_stb: float


def phase_properties(oil_rate_stbd: float, pressure_pa: float,
                     temperature_k: float, inputs: WellInputs) -> PhaseProperties:
    if not all(isfinite(x) and x > 0 for x in (oil_rate_stbd, pressure_pa, temperature_k)):
        raise ValueError("Rate, absolute pressure and temperature must be positive.")

    # Split stock-tank liquid into oil and water and conserve total produced gas.
    water_rate_stbd = oil_rate_stbd * inputs.water_cut / (1 - inputs.water_cut)
    pressure_psia = pressure_pa / PSI_TO_PA
    rs = inputs.bubble_point_rs_scf_stb * min(pressure_psia / inputs.bubble_point_psia, 1.0)
    rs = min(rs, inputs.producing_gor_scf_stb)
    free_gas_scf_d = oil_rate_stbd * (inputs.producing_gor_scf_stb - rs)

    # Actual volumes at local pressure and temperature.
    oil_std_m3_s = oil_rate_stbd * BBL_TO_M3 / SECONDS_PER_DAY
    water_std_m3_s = water_rate_stbd * BBL_TO_M3 / SECONDS_PER_DAY
    qo = oil_std_m3_s * inputs.oil_fvf
    qw = water_std_m3_s * inputs.water_fvf
    bg = inputs.gas_z_factor * STANDARD_PRESSURE_PA / pressure_pa * temperature_k / STANDARD_TEMPERATURE_K
    qg = free_gas_scf_d * SCF_TO_M3 / SECONDS_PER_DAY * bg

    # Include dissolved gas mass in the live oil. Gas SG is relative to standard air.
    gas_std_density = inputs.gas_specific_gravity * 1.225
    dissolved_gas_mass = oil_rate_stbd * rs * SCF_TO_M3 / SECONDS_PER_DAY * gas_std_density
    oil_mass = oil_std_m3_s * 1000 * inputs.oil_specific_gravity + dissolved_gas_mass
    water_mass = water_std_m3_s * 1000 * inputs.water_specific_gravity
    liquid_density = (oil_mass + water_mass) / (qo + qw)
    liquid_viscosity = (qo * inputs.oil_viscosity_cp + qw * inputs.water_viscosity_cp) / (qo + qw)

    return PhaseProperties(qo + qw, qg, liquid_density, gas_std_density / bg,
                           liquid_viscosity * 0.001, inputs.gas_viscosity_cp * 0.001,
                           inputs.surface_tension_n_m, rs)
