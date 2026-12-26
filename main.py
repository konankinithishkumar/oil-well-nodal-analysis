"""Run the complete nodal analysis and export reproducible results."""
import argparse
import csv
import json
from dataclasses import asdict, replace
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from src.parameters import WellInputs, FT_TO_M, PSI_TO_PA
from src.ipr import VogelIPR
from src.vlp import pressure_traverse
from src.nodal_analysis import solve_nodal, preferred_point
from src.sensitivity import run_sensitivity


def save_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def save_plot(fig, path):
    fig.tight_layout()
    fig.savefig(path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_nodal(rates, ipr_pressures, vlp_pressures, points, ipr, output):
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(np.r_[0, rates], np.r_[ipr.reservoir_pressure_psia, ipr_pressures],
            color="#1769aa", linewidth=2.4, label="Vogel IPR")
    ax.plot(rates, vlp_pressures, color="#c06b16", linewidth=2.4, label="Beggs–Brill VLP")
    for i, point in enumerate(points):
        ax.scatter(point.oil_rate_stbd, point.bottomhole_pressure_psia,
                   color="#147d64", zorder=4, label="Intersection" if i == 0 else None)
        ax.axvline(point.oil_rate_stbd, color="#147d64", linestyle=":", alpha=0.6)
        ax.annotate(f"{point.oil_rate_stbd:,.0f} STB/d\n{point.bottomhole_pressure_psia:,.0f} psia",
                    (point.oil_rate_stbd, point.bottomhole_pressure_psia),
                    xytext=(-40, 65), textcoords="offset points", ha="right",
                    arrowprops={"arrowstyle": "->", "color": "#147d64"})
    ax.set(xlabel="Stock-tank oil production (STB/day)", ylabel="Bottomhole pressure (psia)",
           title="Nodal analysis | Synthetic vertical oil well", xlim=(0, ipr.max_oil_rate_stbd), ylim=(0, None))
    ax.grid(alpha=0.2)
    ax.legend()
    save_plot(fig, output / "nodal_analysis.png")


def export_profile(inputs, point, output):
    _, profile = pressure_traverse(point.oil_rate_stbd, inputs, keep_profile=True)
    rows = []
    for p in profile:
        f = p.flow
        conversion = FT_TO_M / PSI_TO_PA
        rows.append({
            "midpoint_depth_ft": p.midpoint_depth_ft,
            "midpoint_pressure_psia": p.midpoint_pressure_psia,
            "temperature_f": p.temperature_f,
            "end_depth_ft": p.end_depth_ft,
            "end_pressure_psia": p.end_pressure_psia,
            "regime": f.regime,
            "no_slip_liquid_fraction": f.no_slip_liquid_fraction,
            "liquid_holdup": f.liquid_holdup,
            "superficial_liquid_m_s": f.superficial_liquid_m_s,
            "superficial_gas_m_s": f.superficial_gas_m_s,
            "froude": f.froude,
            "reynolds": f.reynolds,
            "liquid_velocity_number": f.liquid_velocity_number,
            "dissolved_gor_scf_stb": f.dissolved_gor_scf_stb,
            "liquid_density_kg_m3": f.liquid_density_kg_m3,
            "gas_density_kg_m3": f.gas_density_kg_m3,
            "no_slip_density_kg_m3": f.no_slip_density_kg_m3,
            "slip_density_kg_m3": f.slip_density_kg_m3,
            "no_slip_darcy_factor": f.no_slip_darcy_factor,
            "two_phase_darcy_factor": f.two_phase_darcy_factor,
            "elevation_psi_ft": f.elevation_pa_m * conversion,
            "friction_psi_ft": f.friction_pa_m * conversion,
            "acceleration_psi_ft": f.acceleration_pa_m * conversion,
            "total_psi_ft": f.total_pa_m * conversion,
            "acceleration_number": f.acceleration_number,
        })
    save_csv(output / "pressure_traverse.csv", rows)
    depths = [r["midpoint_depth_ft"] for r in rows]
    fig, axes = plt.subplots(1, 3, figsize=(12, 5), sharey=True)
    axes[0].plot([inputs.wellhead_pressure_psia] + [r["end_pressure_psia"] for r in rows],
                 [0] + [r["end_depth_ft"] for r in rows], color="#1769aa", lw=2)
    axes[0].set(xlabel="Pressure (psia)", ylabel="Depth below wellhead (ft)", title="Pressure traverse")
    axes[1].plot([r["liquid_holdup"] for r in rows], depths, label="Liquid holdup", color="#147d64")
    axes[1].plot([r["no_slip_liquid_fraction"] for r in rows], depths, "--", label="No-slip fraction", color="#c06b16")
    axes[1].set(xlabel="Liquid fraction", title="Gas–liquid slip", xlim=(0, 1))
    axes[1].legend(fontsize=9)
    for name, color in [("elevation", "#1769aa"), ("friction", "#c06b16"), ("acceleration", "#147d64")]:
        axes[2].plot([r[f"{name}_psi_ft"] for r in rows], depths, label=name.title(), color=color)
    axes[2].set(xlabel="Gradient (psi/ft)", title="Pressure loss components")
    axes[2].legend(fontsize=9)
    axes[0].invert_yaxis()
    for ax in axes:
        ax.grid(alpha=0.2)
    fig.suptitle(f"At the selected operating rate of {point.oil_rate_stbd:,.0f} STB/day", fontsize=13)
    save_plot(fig, output / "pressure_traverse.png")
    return rows


def plot_sensitivity(rows, base_rate, output):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))
    parameters = list(dict.fromkeys(row["parameter"] for row in rows))
    for ax, parameter in zip(axes.flat, parameters):
        group = [r for r in rows if r["parameter"] == parameter]
        values = [r["value"] for r in group]
        rates = [r["oil_rate_stbd"] if r["oil_rate_stbd"] is not None else np.nan for r in group]
        ax.plot(values, rates, marker="o", color="#1769aa", linewidth=2)
        if base_rate is not None:
            ax.axhline(base_rate, color="#777777", label="Base rate", linestyle="--", lw=1)
        for r in group:
            if r["oil_rate_stbd"] is None:
                ax.annotate("No selected point", (r["value"], 0.05), xycoords=("data", "axes fraction"),
                            ha="center", fontsize=8)
        ax.set(xlabel=parameter, ylabel="Oil rate (STB/day)")
        ax.grid(alpha=0.2)
    if base_rate is not None:
        axes.flat[0].legend(loc="best", fontsize=9)
    fig.suptitle("One-parameter production sensitivity | Synthetic well", fontsize=15)
    save_plot(fig, output / "sensitivity_analysis.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"), help="Output directory")
    args = parser.parse_args()
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    inputs = WellInputs()
    inputs.validate()
    ipr = VogelIPR.from_test(inputs)
    rates, pressures, vlp, points = solve_nodal(ipr, inputs)
    point = preferred_point(points)
    summary = {
        "data_source": "Synthetic academic case; not an actual field well.",
        "inputs": asdict(inputs),
        "vogel_maximum_oil_rate_stbd": ipr.max_oil_rate_stbd,
        "vlp_scan_samples": len(rates),
        "invalid_vlp_samples": int(np.count_nonzero(~np.isfinite(vlp))),
        "scan_min_oil_rate_stbd": float(rates[0]),
        "scan_max_oil_rate_stbd": float(rates[-1]),
        "operating_points": [dict(asdict(p), downward_crossing=bool(p.downward_crossing)) for p in points],
        "selected_operating_rate_stbd": point.oil_rate_stbd if point else None,
        "selected_bottomhole_pressure_psia": point.bottomhole_pressure_psia if point else None,
    }
    save_csv(output / "nodal_curve.csv", [
        {"oil_rate_stbd": 0, "ipr_pressure_psia": ipr.reservoir_pressure_psia, "vlp_pressure_psia": ""},
        *[{"oil_rate_stbd": q, "ipr_pressure_psia": p, "vlp_pressure_psia": v if np.isfinite(v) else ""}
          for q, p, v in zip(rates, pressures, vlp)],
    ])
    plot_nodal(rates, pressures, vlp, points, ipr, output)

    if point:
        rows = export_profile(inputs, point, output)
        dz_ft = inputs.tubing_length_ft / inputs.segments
        summary["pressure_loss_psi"] = {
            component: sum(row[f"{component}_psi_ft"] * dz_ft for row in rows)
            for component in ("elevation", "friction", "acceleration")
        }
        summary["pressure_traverse_convergence"] = [
            {"segments": count, "bottomhole_pressure_psia":
                pressure_traverse(point.oil_rate_stbd, replace(inputs, segments=count))[0]}
            for count in (50, 100, 200, 400)
        ]
        print(f"Operating oil rate: {point.oil_rate_stbd:,.2f} STB/day")
        print(f"Operating bottomhole pressure: {point.bottomhole_pressure_psia:,.2f} psia")
    else:
        # Do not leave misleading profiles from a previous run in the same folder.
        for filename in ("pressure_traverse.csv", "pressure_traverse.png"):
            (output / filename).unlink(missing_ok=True)
        print("No downward crossing detected in the searched rate interval.")
    sensitivity = run_sensitivity(inputs, ipr)
    save_csv(output / "sensitivity_analysis.csv", sensitivity)
    plot_sensitivity(sensitivity, point.oil_rate_stbd if point else None, output)
    with (output / "summary.json").open("w", encoding="utf-8") as file:
        json.dump(summary, file, indent=2)
    print(f"Results saved to {output.resolve()}")


if __name__ == "__main__":
    main()
