"""Integrate the local pressure gradient down a vertical tubing string."""
from dataclasses import dataclass
from math import isfinite
from .parameters import WellInputs, PSI_TO_PA, FT_TO_M, IN_TO_M
from .pvt import phase_properties
from .beggs_brill import FlowState, pressure_gradient


@dataclass(frozen=True)
class TraversePoint:
    midpoint_depth_ft: float
    midpoint_pressure_psia: float
    temperature_f: float
    end_depth_ft: float
    end_pressure_psia: float
    flow: FlowState


def pressure_traverse(oil_rate_stbd: float, inputs: WellInputs, keep_profile=False):
    """Return calculated bottomhole pressure and optional per-segment diagnostics."""
    inputs.validate()
    if not isfinite(oil_rate_stbd) or oil_rate_stbd <= 0:
        raise ValueError("Steady flowing VLP requires a positive oil rate.")
    length = inputs.tubing_length_ft * FT_TO_M
    dz = length / inputs.segments
    diameter = inputs.tubing_id_in * IN_TO_M
    roughness = inputs.roughness_in * IN_TO_M
    pressure = inputs.wellhead_pressure_psia * PSI_TO_PA
    points = []

    def temperature(depth_m):
        f = inputs.wellhead_temperature_f + (inputs.bottomhole_temperature_f -
                inputs.wellhead_temperature_f) * depth_m / length
        return f, (f - 32) * 5 / 9 + 273.15

    def flow_at(p, z):
        _, temp_k = temperature(z)
        return pressure_gradient(phase_properties(oil_rate_stbd, p, temp_k, inputs),
                                 diameter, roughness, p)

    for i in range(inputs.segments):
        start = i * dz
        middle = start + dz / 2
        # Explicit midpoint integration: predict midpoint pressure, then use that gradient.
        initial_flow = flow_at(pressure, start)
        midpoint_pressure = pressure + initial_flow.total_pa_m * dz / 2
        flow = flow_at(midpoint_pressure, middle)
        pressure += flow.total_pa_m * dz
        if keep_profile:
            points.append(TraversePoint(middle / FT_TO_M, midpoint_pressure / PSI_TO_PA,
                                       temperature(middle)[0], (start + dz) / FT_TO_M,
                                       pressure / PSI_TO_PA, flow))

    return pressure / PSI_TO_PA, points
