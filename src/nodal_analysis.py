"""Find intersections between reservoir inflow and tubing outflow."""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq
from .ipr import VogelIPR
from .parameters import WellInputs
from .vlp import pressure_traverse
from .beggs_brill import UnreliableGradientError


@dataclass(frozen=True)
class OperatingPoint:
    oil_rate_stbd: float
    bottomhole_pressure_psia: float
    pressure_residual_psi: float
    downward_crossing: bool


def solve_nodal(ipr: VogelIPR, inputs: WellInputs, samples=100):
    """Scan positive rates, then refine all bracketed roots.

    A downward crossing is a static restoring-pressure indicator, not proof of
    transient well stability. No sign change means no detected operating point.
    """
    inputs.validate()
    if ipr.reservoir_pressure_psia > inputs.bubble_point_psia:
        raise ValueError("Vogel saturated model requires scenario Pr <= bubble point.")
    if not isinstance(samples, int) or samples < 3:
        raise ValueError("Use at least three scan rates.")
    rates = np.linspace(0.005 * ipr.max_oil_rate_stbd, ipr.max_oil_rate_stbd, samples)
    vlp = np.full_like(rates, np.nan)
    for i, rate in enumerate(rates):
        try:
            vlp[i] = pressure_traverse(float(rate), inputs)[0]
        except UnreliableGradientError:
            # Out-of-domain gradients are not physical operating solutions.
            continue
    ipr_pressures = np.array([ipr.pressure(float(rate)) for rate in rates])
    residuals = ipr_pressures - vlp
    points = []

    def residual(q):
        return ipr.pressure(q) - pressure_traverse(q, inputs)[0]

    for i in range(len(rates) - 1):
        left, right = residuals[i:i + 2]
        if not np.isfinite(left) or not np.isfinite(right):
            continue
        if left * right > 0:
            continue
        try:
            root = brentq(residual, float(rates[i]), float(rates[i + 1]), xtol=1e-8)
            mismatch = residual(root)
        except UnreliableGradientError:
            continue
        # A regime switch can be discontinuous: reject a sign-change jump, not a root.
        if abs(mismatch) > 0.0001:
            continue
        if points and abs(root - points[-1].oil_rate_stbd) < 1e-4:
            continue
        # Probe both sides for the local sign change rather than trusting the
        # coarse bracket, particularly when a root is exactly a scan sample.
        delta = min(0.01, (rates[i + 1] - rates[i]) / 100)
        downward = False
        if rates[0] <= root - delta and root + delta <= rates[-1]:
            try:
                downward = residual(root - delta) > 0 > residual(root + delta)
            except UnreliableGradientError:
                pass
        points.append(OperatingPoint(root, ipr.pressure(root), mismatch, bool(downward)))
    return rates, ipr_pressures, vlp, points


def preferred_point(points):
    """Report the highest-rate downward crossing, if one is found."""
    candidates = [p for p in points if p.downward_crossing]
    return max(candidates, key=lambda p: p.oil_rate_stbd) if candidates else None
