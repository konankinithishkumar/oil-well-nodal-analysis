# Verification of the analytical model

The included default case uses wholly synthetic inputs. Verification checks
whether the equations and numerical procedures are implemented consistently.
It does not establish prediction accuracy for a real oil well.

## Independent technical checks

### Published intermediate Beggs–Brill example

Brill and Mukherjee (1999), *Multiphase Flow in Wells*, SPE Monograph 17,
Examples 3.2 and 4.7, provide a vertical multiphase-flow example. The benchmark
test uses the published superficial velocities (liquid 3.97 ft/s, gas
3.86 ft/s), phase densities (47.61 and 5.88 lb/ft³), phase viscosities
(0.97 and 0.016 cP), surface tension 8.41 dyn/cm, diameter 0.5 ft,
roughness 0.00006 ft and absolute pressure 1,700 psia.

| Quantity | Published approximate value | This implementation |
|---|---:|---:|
| Horizontal regime classification | Intermittent | Intermittent |
| No-slip liquid fraction | 0.507 | 0.50702 |
| Froude number | 3.81 | 3.81108 |
| Vertical liquid holdup **before Payne correction** | 0.574 | 0.57407 |
| Reynolds number | 315,000 | 315,245 |
| No-slip Darcy friction factor | 0.0155 (Moody diagram) | 0.01530 (Haaland) |

The textbook subsequently uses a Payne holdup adjustment, while the project
does not. Its corrected final pressure gradient therefore is not a directly
comparable benchmark. This test verifies independent intermediate values; it
does not claim a match to the corrected final gradient or to measured data.

### Closed-form liquid-only pressure balance

Set water cut and both producing/solution GOR to zero. With fixed oil
formation volume factor and viscosity, actual oil rate and density are
constant. The exact pressure required at bottomhole is:

```math
P_{wf}=P_{wh}+L(\rho g+f_D\rho v^2/(2D)).
```

The test independently calculates this expression in SI units and compares it
with the segmented pressure traverse. Agreement is within 0.0000001 psi.
The velocity, density, Reynolds number and Haaland friction factor are
calculated directly in the test rather than taken from the tested traverse.

### Numerical consistency for the supplied default case

- Vogel IPR reproduces the synthetic calibration pair exactly to numerical
  tolerance (800 STB/day at 1,800 psia).
- The IPR and VLP pressures agree at an oil rate of 1,111.18169 STB/day
  and BHP of 1,087.88668 psia. Absolute residual is below 0.0001 psi.
- Elevation (763.708 psi), friction (172.794 psi), and acceleration
  (1.385 psi) add to the total tubing pressure loss; adding wellhead pressure
  of 150 psia reproduces calculated BHP.
- The base calculation uses 100 tubing segments and a 100-point flow-rate
  scan. Re-solving with 400 segments and 400 scan points changes the operating
  rate and bottomhole pressure by less than 0.1 STB/day and 0.1 psi,
  respectively.
- At the supplied operating rates of all 12 sensitivity rows, a 400-segment
  traverse differs from the 100-segment result by less than 1 psi.
- All 12 sensitivity rows have one detected downward intersection, no invalid
  sampled VLP values and an absolute pressure residual below 0.0001 psi.
  The three base rows agree with one another; there are nine different non-base
  cases.

The tested rate interval is 0.5% of theoretical qmax through qmax.
A finite rate grid cannot guarantee that every possible tangent or closely
spaced intersection is found, and a static downward pressure crossing is not a
dynamic stability proof. The dense-scan check supports the selected base
operating point.

## Regression and edge cases

The 30 automated tests include:

- Invalid and non-finite inputs; saturated-model pressure domain.
- IPR endpoints, inversion, monotonicity and the fixed-productivity depletion assumption.
- Gas expansion, free/dissolved gas split and phase mass conservation.
- All four regime categories, holdup bounds, transition interpolation,
  single-phase limit and the acceleration validity guard.
- Textbook intermediate quantities and the liquid-only analytical solution.
- Numerical convergence and pressure closure along the tubing.
- High wellhead backpressure, multiple bracketed roots, a tangential sample,
  a discontinuity masquerading as a root, and propagation of unexpected errors.
- Consistency of all sensitivity rows with the base case, fine-grid traverse,
  and pressure residual, plus scenario-domain checks for edited base inputs.

Run from the repository root:

```bash
python -m unittest discover -v
python main.py
```

Only these specific models and scenarios have been verified. Field application
would need measured pressure/rate and PVT data, a benchmark against an
appropriate multiphase simulator or pressure survey, and operational constraints
before making production recommendations.

The included results and test run were generated with Python 3.12,
NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8. The requirements file
specifies compatible version ranges.
