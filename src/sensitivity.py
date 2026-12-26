"""One-variable-at-a-time operating point sensitivity."""
from dataclasses import replace
from math import isfinite
from .parameters import WellInputs
from .ipr import VogelIPR
from .nodal_analysis import solve_nodal, preferred_point


def run_sensitivity(inputs: WellInputs, ipr: VogelIPR):
    groups = {
        "Tubing ID (in)": ("tubing_id_in", [1.995, 2.441, 2.992, 3.476]),
        "Reservoir pressure (psia)": ("reservoir_pressure_psia", [2200, 2600, 3000, 3200]),
        "Wellhead pressure (psia)": ("wellhead_pressure_psia", [100, 150, 250, 400]),
    }
    inputs.validate()
    rows = []
    for parameter, (field, values) in groups.items():
        base_value = ipr.reservoir_pressure_psia if field == "reservoir_pressure_psia" else getattr(inputs, field)
        # Include the edited base case. Keep the published scenario values where valid.
        for value in sorted(set(values + [base_value])):
            if field == "reservoir_pressure_psia" and value > inputs.bubble_point_psia:
                continue
            if field == "tubing_id_in" and value <= inputs.roughness_in:
                continue
            case_inputs, case_ipr = inputs, ipr
            if field == "reservoir_pressure_psia":
                # Only the IPR changes in this isolated depletion scenario.
                # Hold the base PVT assumptions, GOR, water cut and tubing constant.
                case_ipr = ipr.at_reservoir_pressure(value)
            else:
                case_inputs = replace(inputs, **{field: value})
                case_inputs.validate()
            _, _, vlp, points = solve_nodal(case_ipr, case_inputs)
            point = preferred_point(points)
            rows.append({
                "parameter": parameter,
                "value": value,
                "oil_rate_stbd": point.oil_rate_stbd if point else None,
                "bottomhole_pressure_psia": point.bottomhole_pressure_psia if point else None,
                "intersections": len(points),
                "is_base_case": value == base_value,
                "pressure_residual_psi": point.pressure_residual_psi if point else None,
                "invalid_vlp_samples": sum(not isfinite(v) for v in vlp),
                "status": "downward crossing" if point else "no downward crossing detected",
            })
    return rows
