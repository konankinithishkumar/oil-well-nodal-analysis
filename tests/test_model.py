"""Analytical checks and numerical consistency tests for the synthetic model."""

import unittest
from dataclasses import replace
from src.parameters import (
    WellInputs, PSI_TO_PA, IN_TO_M, FT_TO_M, G,
    BBL_TO_M3, SCF_TO_M3, SECONDS_PER_DAY,
)
from src.ipr import VogelIPR
from src.pvt import phase_properties, PhaseProperties
from src.beggs_brill import flow_regime, liquid_holdup, darcy_friction_factor, pressure_gradient
from src.vlp import pressure_traverse
from src.nodal_analysis import solve_nodal, preferred_point


class InputTests(unittest.TestCase):
    def test_invalid_inputs(self):
        for kwargs in ({"water_cut": 1}, {"tubing_id_in": 0}, {"reservoir_pressure_psia": 3500},
                       {"segments": 1}, {"producing_gor_scf_stb": 200}, {"oil_fvf": float("nan")}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                replace(WellInputs(), **kwargs).validate()


class IPRTests(unittest.TestCase):
    def setUp(self):
        self.inputs = WellInputs()
        self.ipr = VogelIPR.from_test(self.inputs)

    def test_calibration(self):
        self.assertAlmostEqual(self.ipr.oil_rate(1800), 800)
        self.assertAlmostEqual(self.ipr.max_oil_rate_stbd, 1351.35135135)

    def test_endpoints(self):
        self.assertAlmostEqual(self.ipr.oil_rate(3000), 0)
        self.assertAlmostEqual(self.ipr.oil_rate(0), self.ipr.max_oil_rate_stbd)

    def test_inverse_and_monotonicity(self):
        for q in (0, 200, 800, 1200, self.ipr.max_oil_rate_stbd):
            self.assertAlmostEqual(self.ipr.oil_rate(self.ipr.pressure(q)), q)
        self.assertGreater(self.ipr.pressure(200), self.ipr.pressure(800))

    def test_depletion_keeps_productivity_slope(self):
        depleted = self.ipr.at_reservoir_pressure(2400)
        self.assertAlmostEqual(depleted.max_oil_rate_stbd / 2400, self.ipr.max_oil_rate_stbd / 3000)


class PVTTests(unittest.TestCase):
    def test_gas_expansion_and_solution_gas(self):
        i = WellInputs()
        low = phase_properties(800, 200 * PSI_TO_PA, 330, i)
        high = phase_properties(800, 2000 * PSI_TO_PA, 330, i)
        self.assertGreater(low.gas_rate_m3_s, high.gas_rate_m3_s)
        self.assertLess(low.gas_density_kg_m3, high.gas_density_kg_m3)
        self.assertLess(low.dissolved_gor_scf_stb, high.dissolved_gor_scf_stb)

    def test_mass_balance(self):
        i = WellInputs()
        q = 800
        water = q * i.water_cut / (1 - i.water_cut)
        mass = ((q * i.oil_specific_gravity + water * i.water_specific_gravity)
                * BBL_TO_M3 * 1000 + q * i.producing_gor_scf_stb * SCF_TO_M3 * 1.225 * i.gas_specific_gravity)
        for p in (150, 1000, 3000):
            s = phase_properties(q, p * PSI_TO_PA, 330, i)
            actual = s.liquid_rate_m3_s * s.liquid_density_kg_m3 + s.gas_rate_m3_s * s.gas_density_kg_m3
            self.assertAlmostEqual(actual, mass / SECONDS_PER_DAY)


class CorrelationTests(unittest.TestCase):
    def test_regimes(self):
        for fr, expected in ((0.01, "segregated"), (0.4, "transition"),
                             (5, "intermittent"), (500, "distributed")):
            self.assertEqual(flow_regime(0.2, fr), expected)
            holdup = liquid_holdup(expected, 0.2, fr, 1.0)
            self.assertTrue(0.2 <= holdup <= 1)

    def test_holdup_horizontal_map_boundaries(self):
        cl = 0.2
        l2 = 0.0009252 * cl**-2.4684
        l3 = 0.1 * cl**-1.4516
        self.assertAlmostEqual(liquid_holdup("transition", cl, l2, 1),
                               liquid_holdup("segregated", cl, l2, 1))
        self.assertAlmostEqual(liquid_holdup("transition", cl, l3, 1),
                               liquid_holdup("intermittent", cl, l3, 1))

    def test_laminar_friction(self):
        self.assertAlmostEqual(darcy_friction_factor(1000, 0.001), 0.064)

    def test_single_phase_limit(self):
        p = PhaseProperties(0.001, 0, 850, 10, 0.005, 0.000015, 0.025, 0)
        d = 2.441 * IN_TO_M
        f = pressure_gradient(p, d, 0, 1000 * PSI_TO_PA)
        self.assertEqual(f.liquid_holdup, 1)
        self.assertAlmostEqual(f.elevation_pa_m, 850 * G)
        self.assertAlmostEqual(f.acceleration_pa_m, 0)
        expected = darcy_friction_factor(f.reynolds, 0) * 850 * f.superficial_liquid_m_s**2 / (2 * d)
        self.assertAlmostEqual(f.friction_pa_m, expected)


class NodalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs = WellInputs()
        cls.ipr = VogelIPR.from_test(cls.inputs)
        _, _, _, points = solve_nodal(cls.ipr, cls.inputs)
        cls.point = preferred_point(points)

    def test_operating_point(self):
        self.assertIsNotNone(self.point)
        q = self.point.oil_rate_stbd
        self.assertTrue(0 < q < self.ipr.max_oil_rate_stbd)
        self.assertAlmostEqual(pressure_traverse(q, self.inputs)[0], self.ipr.pressure(q), places=3)
        self.assertTrue(self.point.downward_crossing)

    def test_pressure_traverse_components(self):
        p, profile = pressure_traverse(self.point.oil_rate_stbd, self.inputs, True)
        prev = self.inputs.wellhead_pressure_psia
        integrated = 0
        dz = self.inputs.tubing_length_ft * FT_TO_M / self.inputs.segments
        for row in profile:
            f = row.flow
            self.assertGreater(row.end_pressure_psia, prev)
            self.assertTrue(0 < f.no_slip_liquid_fraction <= f.liquid_holdup <= 1)
            self.assertAlmostEqual(f.total_pa_m, f.elevation_pa_m + f.friction_pa_m + f.acceleration_pa_m)
            integrated += f.total_pa_m * dz / PSI_TO_PA
            prev = row.end_pressure_psia
        self.assertAlmostEqual(p, self.inputs.wellhead_pressure_psia + integrated, places=6)

    def test_grid_convergence(self):
        q = self.point.oil_rate_stbd
        coarse = pressure_traverse(q, self.inputs)[0]
        fine = pressure_traverse(q, replace(self.inputs, segments=400))[0]
        self.assertLess(abs(coarse - fine) / fine, 0.01)

    def test_no_natural_flow_at_high_backpressure(self):
        high = replace(self.inputs, wellhead_pressure_psia=3500)
        _, _, _, points = solve_nodal(self.ipr, high, samples=30)
        self.assertIsNone(preferred_point(points))


if __name__ == "__main__":
    unittest.main()
