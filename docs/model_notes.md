# Model notes

## 1. Bottomhole node

The inflow curve gives available flowing bottomhole pressure for a given stock-
tank oil production rate. The outflow curve gives the required bottomhole
pressure to lift the associated oil, water and gas to the specified wellhead
pressure. The two pressures must agree at a steady operating point.

The calculated flowing pressure at the node is not the average reservoir pressure: pressure
drawdown is needed to drive flow through the reservoir.

## 2. Vogel IPR

For the saturated oil case, the empirical relationship is

```math
q_o=q_{max}[1-0.2(P_{wf}/P_r)-0.8(P_{wf}/P_r)^2].
```

Using the reference test, qmax = 800 / (1 - 0.2 × 0.6 - 0.8 × 0.6²) =
1,351.35 STB/day. For a prescribed oil rate, the non-negative inverse is

```math
P_{wf}=P_r\frac{-0.2+\sqrt{0.04+3.2(1-q_o/q_{max})}}{1.6}.
```

The code uses the algebraically equivalent rationalized inverse to avoid subtracting nearly equal numbers close to qmax.

At shut-in q = 0 and Pwf = Pr. At zero BHP q = qmax (theoretical).
In an undersaturated reservoir where Pwf stays above bubble point, a linear
productivity-index equation is generally more suitable. A composite model
can link the linear region to the saturated Vogel region.

In the depletion sensitivity, qmax is scaled with Pr. This holds
the local near-shut-in productivity slope 1.8 qmax / Pr constant.
It is an assumption, not an independently measured reservoir law.

## 3. Fluid properties and units

Oil rate qo is in STB/day. With stock-tank water cut WC and producing GOR Rp:

```math
q_w=q_o\frac{WC}{1-WC}
\qquad q_{g,free,sc}=q_o(R_p-R_s).
```

Solution GOR is approximated by Rs = Rsb × min(P/Pb, 1).
Gas formation volume factor, expressed in actual m³ per standard m³, is:

```math
B_g=Z\frac{P_{sc}}{P}\frac{T}{T_{sc}}.
```

The standard state is 14.7 psia and 60 °F, with standard compressibility
factor taken as one. Convert pressure to Pa and temperature to Kelvin.
Convert STB to m³ (1 barrel = 0.158987 m³) and scf to m³
(1 scf = 0.02831685 m³), then divide by 86,400 seconds/day.
Apply Bo and Bw to oil and water volumes. Apply Bg to free gas volume.
Live-oil mass includes dissolved gas; free-gas mass plus live-oil mass
plus water mass is conserved. The local gas density is standard gas density
divided by Bg. Liquid density is total oil-plus-water mass divided by
their local volume sum; viscosity is a simple volume-weighted average.

## 4. Beggs–Brill flow correlation

The implemented version is the updated horizontal regime map followed by the
uphill correction for a vertical pipe. It treats gas and effective liquid as
two phases and assumes steady concurrent upward flow.

### 4.1 Local velocities and dimensionless groups

For pipe area A:

```math
v_{sl}=Q_L/A,\quad v_{sg}=Q_g/A,\quad v_m=v_{sl}+v_{sg}
```

```math
C_L=v_{sl}/v_m,\quad N_{Fr}=v_m^2/(gD),\quad
N_{Lv}=v_{sl}(\rho_L/(g\sigma))^{1/4}
```

Superficial velocity is the velocity a phase would have if it occupied
the entire pipe cross section. CL is the no-slip liquid volume fraction
based on local flowing volumes, not the actual occupied liquid fraction HL.
Water cut is a different quantity, defined at stock-tank conditions.

Gas generally moves faster than liquid in upward multiphase flow, so
HL can exceed CL. Holdup changes the elevation term through the in-situ
mixture density.

### 4.2 Flow map and horizontal holdup

The regime boundaries (L1–L4) use the updated Beggs–Brill map:

```math
L_1=316 C_L^{0.302},\quad L_2=0.0009252 C_L^{-2.4684},
\quad L_3=0.1 C_L^{-1.4516},\quad L_4=0.5 C_L^{-6.738}
```

The horizontal regime is determined using CL and Fr, with four categories:
segregated, intermittent, distributed and transition. These labels are
empirical correlation classifications, not direct observation of vertical
bubble/slug/churn/annular patterns.

For each non-transition category:

```math
H_L(0)=a C_L^b/N_{Fr}^c.
```

| Regime | a | b | c |
| --- | ---: | ---: | ---: |
| Segregated | 0.98 | 0.4846 | 0.0868 |
| Intermittent | 0.845 | 0.5351 | 0.0173 |
| Distributed | 1.065 | 0.5824 | 0.0609 |

Horizontal holdup is bounded below by CL.

### 4.3 Uphill correction

For angle θ from the horizontal:

```math
H_L(\theta)=H_L(0)\left[1+C(\sin(1.8\theta)-\tfrac13\sin^3(1.8\theta))\right]
```

```math
C=\max(0,(1-C_L)\ln(d C_L^e N_{Lv}^f N_{Fr}^g)).
```

θ = π/2 radians for the vertical tubing. Distributed uphill flow uses C = 0.
For segregated uphill, (d,e,f,g) = (0.011,-3.768,3.539,-1.614);
intermittent uphill uses (2.96,0.305,-0.4473,0.0978).
Transition holdup is calculated by blending the segregated and intermittent
uphill results with weight (L3 − Fr)/(L3 − L2) on the segregated result.
The final holdup is bounded between CL and one for this upward-only model.
No optional Payne correction is applied (the textbook variant applies an uphill
factor of 0.924); different variants may produce different results.

### 4.4 Density and friction

```math
\rho_{ns}=C_L\rho_L+(1-C_L)\rho_g,\quad
\rho_s=H_L\rho_L+(1-H_L)\rho_g.
```

Calculate no-slip viscosity with CL and then Reynolds number
Re = ρns vm D / μns. Use Darcy friction factors (not Fanning factors):
64/Re for laminar flow, Haaland for turbulent flow and a linear blend
between Re 2,300 and 4,000.

```math
f_{ns}=\left[-1.8\log_{10}((\epsilon/(3.7D))^{1.11}+6.9/Re)\right]^{-2}.
```

The two-phase adjustment is f_tp = f_ns exp(S), where y = CL / HL².
For 1 < y < 1.2, S = ln(2.2y − 1.2); otherwise:

```math
S=\frac{\ln y}{-0.0523+3.182\ln y-0.8725(\ln y)^2+0.01853(\ln y)^4}.
```

At y = 1, S = 0. With no free gas, the model reduces to liquid-only flow
with holdup one and no gas acceleration.

### 4.5 Pressure gradient

For vertical tubing, positive gradients in the downward integration direction:

```math
G_e=\rho_s g,\quad G_f=\frac{f_{tp}\rho_{ns}v_m^2}{2D},\quad
E_k=\frac{\rho_s v_m v_{sg}}{P}.
```

```math
G_{total}=\frac{G_e+G_f}{1-E_k},\quad G_a=G_{total}-G_e-G_f.
```

All gradients are Pa/m; P is absolute pressure in Pa. Report gradients
in psi/ft using 0.3048 / 6894.757293168. The acceleration correction is
small in this base case but retained. A segment with Ek ≥ 0.95 is rejected
because the gradient becomes unreliable near the mathematical singularity.
This is a numerical validity guard, not a well safety criterion.

## 5. Pressure traverse and nodal solution

Start at the surface pressure; depth increases downward. At each step of
length Δz:

1. Evaluate fluid properties and gradient at segment start.
2. Estimate Pmid = Pstart + Gstart Δz/2.
3. Evaluate fluid properties and gradient at midpoint pressure and depth.
4. Set Pend = Pstart + Gmid Δz.
5. Repeat until bottomhole depth is reached.

Pressure increases downward even though production flows upward. This is
because the integration starts from the known surface boundary condition and
calculates the pressure required below it.

Compute VLP across positive oil rates, from 0.5% of qmax to qmax. For a rate q,
R(q) = P_IPR(q) − P_VLP(q). Find sign changes in R, use Brent's method
to solve for zero, and verify the pressure residual. Discard roots with
absolute residual above 0.0001 psi because regime boundaries can introduce jumps.
A local residual probe on both sides checks the downward crossing.
Only known acceleration-limit errors mark rate samples invalid; unexpected
calculation errors are not silently treated as no-flow. The output includes
the count of invalid samples. The highest-rate downward crossing is selected if present. A static crossing
criterion does not capture transient multiphase instabilities.

## 6. Model scope

The empirical correlation was developed with air–water laboratory data
in 1 and 1.5 inch laboratory pipes at average pressures of roughly 35–95 psia.
Our synthetic oil-well diameter and pressure are outside those original
experimental ranges. This extrapolation is an important limitation.
Field calibration would require measured PVT, well geometry and pressure
survey or production-test data. The assumptions and extrapolation limit
predictive accuracy. A realistic follow-up would compare Beggs–Brill with
Hagedorn–Brown for a vertical well, calibrate both against a pressure survey,
and choose the correlation based on errors rather than reputation.
