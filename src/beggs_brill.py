"""Beggs–Brill (updated flow map) for vertical upward flow, SI units.

Oil and water are treated as one effective liquid. Uses a rough-pipe Haaland
Darcy friction factor, and the original uphill holdup inclination expression.
"""
from dataclasses import dataclass
from math import exp, isfinite, log, log10, pi, sin
from .parameters import G
from .pvt import PhaseProperties


class UnreliableGradientError(ValueError):
    """Pressure gradient outside the supported acceleration range."""


@dataclass(frozen=True)
class FlowState:
    regime: str
    no_slip_liquid_fraction: float
    liquid_holdup: float
    superficial_liquid_m_s: float
    superficial_gas_m_s: float
    froude: float
    reynolds: float
    elevation_pa_m: float
    friction_pa_m: float
    acceleration_pa_m: float
    total_pa_m: float
    acceleration_number: float
    liquid_density_kg_m3: float
    gas_density_kg_m3: float
    no_slip_density_kg_m3: float
    slip_density_kg_m3: float
    no_slip_darcy_factor: float
    two_phase_darcy_factor: float
    liquid_velocity_number: float
    dissolved_gor_scf_stb: float


def flow_regime(cl, fr):
    l1 = 316 * cl**0.302
    l2 = 0.0009252 * cl**-2.4684
    l3 = 0.1 * cl**-1.4516
    l4 = 0.5 * cl**-6.738
    if (cl < 0.01 and fr < l1) or (cl >= 0.01 and fr < l2):
        return "segregated"
    if cl >= 0.01 and l2 <= fr <= l3:
        return "transition"
    if (0.01 <= cl < 0.4 and l3 < fr <= l1) or (cl >= 0.4 and l3 < fr <= l4):
        return "intermittent"
    return "distributed"


def _inclined_holdup(regime, cl, fr, nlv):
    # Horizontal holdup: a * CL^b / Fr^c.
    a, b, c = {
        "segregated": (0.98, 0.4846, 0.0868),
        "intermittent": (0.845, 0.5351, 0.0173),
        "distributed": (1.065, 0.5824, 0.0609),
    }[regime]
    horizontal = max(cl, a * cl**b / fr**c)
    # Uphill correction; angle = 90 degrees from horizontal.
    if regime == "distributed":
        correction = 0.0
    else:
        d, e, f, g = {
            "segregated": (0.011, -3.768, 3.539, -1.614),
            "intermittent": (2.96, 0.305, -0.4473, 0.0978),
        }[regime]
        correction = max(0.0, (1 - cl) * log(d * cl**e * nlv**f * fr**g))
    s = sin(1.8 * pi / 2)
    holdup = horizontal * (1 + correction * (s - s**3 / 3))
    return min(1.0, max(cl, holdup))


def liquid_holdup(regime, cl, fr, nlv):
    if regime == "transition":
        l2 = 0.0009252 * cl**-2.4684
        l3 = 0.1 * cl**-1.4516
        weight = (l3 - fr) / (l3 - l2)
        return (weight * _inclined_holdup("segregated", cl, fr, nlv)
                + (1 - weight) * _inclined_holdup("intermittent", cl, fr, nlv))
    return _inclined_holdup(regime, cl, fr, nlv)


def darcy_friction_factor(reynolds, relative_roughness):
    """Laminar 64/Re; Haaland for turbulent flow; blend in transition."""
    if not isfinite(reynolds) or reynolds <= 0:
        raise ValueError("Reynolds number must be positive.")
    if not 0 <= relative_roughness < 1:
        raise ValueError("Relative roughness must be in [0, 1).")
    laminar = 64 / reynolds
    if reynolds <= 2300:
        return laminar
    turbulent = (-1.8 * log10((relative_roughness / 3.7)**1.11 + 6.9 / reynolds))**-2
    if reynolds >= 4000:
        return turbulent
    weight = (reynolds - 2300) / (4000 - 2300)
    return (1 - weight) * laminar + weight * turbulent


def _friction_multiplier(cl, hl):
    y = cl / hl**2
    if abs(y - 1) < 1e-10:
        return 1.0
    if 1 < y < 1.2:
        s = log(2.2 * y - 1.2)
    else:
        x = log(y)
        s = x / (-0.0523 + 3.182 * x - 0.8725 * x**2 + 0.01853 * x**4)
    return exp(s)


def pressure_gradient(phase: PhaseProperties, diameter_m: float,
                      roughness_m: float, pressure_pa: float) -> FlowState:
    positive = (diameter_m, pressure_pa, phase.liquid_rate_m3_s, phase.liquid_density_kg_m3,
                phase.gas_density_kg_m3, phase.liquid_viscosity_pa_s,
                phase.gas_viscosity_pa_s, phase.surface_tension_n_m)
    if not all(isfinite(x) and x > 0 for x in positive):
        raise ValueError("Geometry, pressure and flowing liquid properties must be finite and positive.")
    if not 0 <= roughness_m < diameter_m or not isfinite(phase.gas_rate_m3_s) or phase.gas_rate_m3_s < 0:
        raise ValueError("Invalid roughness or gas flow rate.")
    area = pi * diameter_m**2 / 4
    vsl = phase.liquid_rate_m3_s / area
    vsg = phase.gas_rate_m3_s / area
    vm = vsl + vsg
    cl = vsl / vm
    fr = vm**2 / (G * diameter_m)
    nlv = vsl * (phase.liquid_density_kg_m3 / (G * phase.surface_tension_n_m))**0.25
    if vsg == 0:
        regime, hl = "single-phase liquid", 1.0
    else:
        regime = flow_regime(cl, fr)
        hl = liquid_holdup(regime, cl, fr, nlv)

    rho_ns = cl * phase.liquid_density_kg_m3 + (1 - cl) * phase.gas_density_kg_m3
    rho_slip = hl * phase.liquid_density_kg_m3 + (1 - hl) * phase.gas_density_kg_m3
    mu_ns = cl * phase.liquid_viscosity_pa_s + (1 - cl) * phase.gas_viscosity_pa_s
    re = rho_ns * vm * diameter_m / mu_ns
    f_ns = darcy_friction_factor(re, roughness_m / diameter_m)
    f_tp = f_ns * _friction_multiplier(cl, hl)

    elevation = rho_slip * G  # vertical uphill
    friction = f_tp * rho_ns * vm**2 / (2 * diameter_m)
    ek = rho_slip * vm * vsg / pressure_pa
    if ek >= 0.95:
        raise UnreliableGradientError("Acceleration term approaches its singular limit; traverse not reliable.")
    total = (elevation + friction) / (1 - ek)
    acceleration = total - elevation - friction
    return FlowState(regime, cl, hl, vsl, vsg, fr, re, elevation, friction,
                     acceleration, total, ek, phase.liquid_density_kg_m3,
                     phase.gas_density_kg_m3, rho_ns, rho_slip, f_ns, f_tp,
                     nlv, phase.dissolved_gor_scf_stb)
