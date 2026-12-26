# Oil Well Performance Analysis Using IPR and VLP

A Python-based nodal analysis project for a hypothetical naturally flowing
vertical oil well. The model combines Vogel's inflow performance relationship
(IPR) with Beggs–Brill multiphase vertical lift performance (VLP) to estimate
the well operating point and study three important production parameters.

All inputs are synthetic. This is an academic engineering analysis, not a
field-calibrated well model or a formal production optimization.

## Results

![IPR and VLP curves](results/nodal_analysis.png)

| Base-case result | Value |
|---|---:|
| Reservoir pressure | 3,000 psia |
| Theoretical maximum oil flow rate (Vogel AOF) | 1,351.35 STB/day |
| Predicted operating oil rate | 1,111.18 STB/day |
| Flowing bottomhole pressure | 1,087.89 psia |
| Wellhead pressure | 150.00 psia |
| Total tubing pressure loss | 937.89 psi |

The predicted operating point is the intersection where the pressure available
from the reservoir (IPR) equals the pressure required to lift fluid through the
tubing (VLP). The flow rate represents stock-tank **oil** rate, not total liquid.
The AOF is a theoretical zero-bottomhole-pressure extrapolation, not an
operating target.

## Methodology

1. **IPR:** Estimate Vogel's maximum flow rate from a synthetic well test
   (800 STB/day at 1,800 psia) and construct the inflow curve.
2. **VLP:** Use simplified pressure-dependent PVT properties and the Beggs–Brill
   gas–liquid correlation to calculate flow regime, liquid holdup and
   elevation, friction and acceleration pressure gradients.
3. **Pressure traverse:** Divide the 5,000 ft vertical tubing into 100
   segments and integrate downward from the known wellhead pressure.
   Repeat at different rates to build the VLP curve.
4. **Nodal analysis:** Find the intersection numerically using Brent's
   root-finding method.
5. **Sensitivity:** Change one input at a time and recalculate the operating
   point.

Detailed equations are in [model notes](docs/model_notes.md).

## Base-case inputs

| Parameter | Value |
|---|---:|
| Reservoir pressure / bubble point | 3,000 / 3,200 psia |
| Synthetic well-test oil rate / BHP | 800 STB/day / 1,800 psia |
| Tubing length (equal to TVD) | 5,000 ft |
| Tubing inside diameter | 2.441 in |
| Tubing roughness | 0.0006 in |
| Wellhead pressure | 150 psia |
| Wellhead / bottomhole temperature | 80 / 180 °F |
| Stock-tank water cut | 20% |
| Producing GOR / bubble-point solution GOR | 750 / 500 scf/STB |
| Oil / water formation volume factors | 1.20 / 1.02 |
| Oil / water / gas viscosity | 5 / 1 / 0.015 cP |
| Oil / water / gas specific gravity | 0.85 / 1.03 / 0.70 |
| Gas compressibility factor | 0.90 |
| Gas–liquid surface tension | 0.025 N/m |

The well-test pair is an independent synthetic inflow calibration datum; it
does not need to have been measured at the chosen base-case wellhead pressure.
Inputs can be edited in `src/parameters.py`.

## Pressure traverse

![Pressure, holdup and pressure-gradient profiles](results/pressure_traverse.png)

| Pressure-loss component | Integrated loss (psi) |
|---|---:|
| Elevation | 763.71 |
| Friction | 172.79 |
| Acceleration | 1.38 |
| Total | 937.89 |

Elevation dominates in this example, accounting for approximately 81% of the
tubing pressure loss. Gas expands toward the surface and the local liquid
holdup exceeds the no-slip liquid fraction. Accounting for gas–liquid slip
improves the physical description compared with a constant-density lift model.

## Sensitivity analysis

![Sensitivity of oil production to three well parameters](results/sensitivity_analysis.png)

| Parameter | Base input | Alternative input | Predicted oil rate (STB/day) |
|---|---:|---:|---:|
| Tubing ID | 2.441 in | 3.476 in | 1,162.85 |
| Reservoir pressure | 3,000 psia | 2,200 psia | 740.67 |
| Wellhead pressure | 150 psia | 400 psia | 971.12 |

- Increasing tubing ID reduces the net lifting requirement over the tested
  range. Larger tubing is not always preferable: low velocities and higher
  holdup may cause lifting difficulties under other conditions.
- Reservoir pressure depletion reduces reservoir deliverability. For this
  illustrative study, the near-shut-in IPR productivity slope is held constant.
- Higher wellhead pressure increases the lifting requirement and reduces
  production rate.

The complete sensitivity table contains 12 rows (nine non-base cases and
three repeated baselines). Water cut and GOR are kept fixed; they are important
inputs to the multiphase correlation but are not separate sensitivity studies.

## Run locally

Python 3.10 or newer is recommended. On Windows, open PowerShell in the project:

```powershell
python -m venv venv
.\venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python main.py
python -m unittest discover -v
```

On macOS/Linux use `python3 -m venv venv` and `source venv/bin/activate`
before the installation and run commands.

If PowerShell activation is blocked, use `.\venv\Scripts\python.exe`
instead of `python`. The project writes the plots and numerical tables to
`results/`. Use `python main.py --output my_results` for a different output
directory.

## Project files

| File | Purpose |
|---|---|
| `main.py` | Execute the complete analysis and save results |
| `src/parameters.py` | Well, fluid and test inputs; unit conversions |
| `src/ipr.py` | Vogel IPR |
| `src/pvt.py` | Simplified local fluid properties |
| `src/beggs_brill.py` | Multiphase flow correlation |
| `src/vlp.py` | Pressure traverse and VLP |
| `src/nodal_analysis.py` | Find the operating point |
| `src/sensitivity.py` | Three one-parameter sensitivity sweeps |
| `results/` | Plots, CSV tables and summary JSON |
| `tests/` | Automated engineering and numerical checks |
| `docs/` | Equation details and verification notes |

## Verification

Thirty automated tests cover calibration, phase mass balance, correlation
calculations, a published Beggs–Brill intermediate-result benchmark, the
single-phase limit, input validation, pressure balance, convergence and
solver edge cases. The base-case intersection pressure residual is below
0.0001 psi; using 400 rather than 100 tubing segments at the base-case
operating rate changes predicted BHP by only about 0.007 psi.

See [verification details](docs/verification.md). Numerical verification is
not the same as real-well validation.

## Assumptions and limitations

- Saturated Vogel IPR (reservoir pressure at or below bubble point). A composite
  linear/Vogel model would be needed for an undersaturated reservoir crossing
  the bubble point.
- A linear solution-GOR approximation and constant Bo, Bw, gas Z, viscosities
  and surface tension are used; PVT is not calibrated against laboratory data.
- Oil and water are treated as one effective liquid. Steady vertical flow and
  constant tubing geometry are assumed.
- Beggs–Brill uses the updated flow map, upward holdup correction without
  optional Payne adjustment, and a Haaland rough-pipe Darcy friction factor.
  The hypothetical well exceeds the original laboratory diameter and pressure
  ranges of the empirical correlation.
- A finite positive-rate search can miss tangent or closely spaced roots.
  A downward pressure-residual crossing is a static screen, not proof of
  transient stability. The gas acceleration validity guard flags unreliable
  rate samples.
- Sensitivity studies do not consider economics, equipment limits, actual
  pressure survey data or full reservoir depletion physics.

## References

- J. V. Vogel (1968), *Inflow Performance Relationships for Solution-Gas Drive
  Wells*, [SPE-1476-PA](https://doi.org/10.2118/1476-PA).
- H. D. Beggs and J. P. Brill (1973), *A Study of Two-Phase Flow in Inclined
  Pipes*, [SPE-4007-PA](https://doi.org/10.2118/4007-PA).
- U.S. Bureau of Safety and Environmental Enforcement, [Multiphase Flow
  Production Model, section 2.5.1](https://www.bsee.gov/sites/bsee.gov/files/tap-technical-assessment-program/300ae.pdf).
- [Whitson Wiki: Beggs and Brill](https://wiki.whitson.com/pipeflow/correlations/beggs_brill/index.html).
- S. E. Haaland (1983), *Simple and Explicit Formulas for the Friction Factor
  in Turbulent Pipe Flow*, [DOI: 10.1115/1.3240948](https://doi.org/10.1115/1.3240948).
- J. P. Brill and H. Mukherjee (1999), *Multiphase Flow in Wells*,
  SPE Monograph 17, Examples 3.2 and 4.7,
  [book record](https://books.google.com/books?id=oo4KAQAAMAAJ).
