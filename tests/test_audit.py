"""Independent benchmark and regression checks for the complete model."""
from dataclasses import replace
from math import pi, log10, isfinite
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from src.parameters import (
    WellInputs, PSI_TO_PA, FT_TO_M, IN_TO_M, BBL_TO_M3, SECONDS_PER_DAY, G,
)
from src.ipr import VogelIPR
from src.pvt import PhaseProperties, phase_properties
from src.beggs_brill import pressure_gradient, UnreliableGradientError
from src.vlp import pressure_traverse
from src.nodal_analysis import solve_nodal, preferred_point
from src.sensitivity import run_sensitivity


class IndependentChecks(TestCase):
    def test_textbook_beggs_brill_intermediate_results(self):
        # Brill & Mukherjee, Multiphase Flow in Wells (1999), Examples 3.2 / 4.7.
        # Compare the reported PRE-Payne holdup, regime, Fr and Re.
        # The book subsequently applies Payne correction (our model does not)
        # and uses a Moody friction factor, so its final corrected gradient is
        # not an apples-to-apples reference for this implementation.
        diameter = 0.5 * FT_TO_M
        area = pi * diameter**2 / 4
        local = PhaseProperties(
            3.97 * FT_TO_M * area, 3.86 * FT_TO_M * area,
            47.61 * 16.01846337, 5.88 * 16.01846337,
            0.00097, 0.000016, 0.00841, 0,
        )
        result = pressure_gradient(local, diameter, 0.00006 * FT_TO_M, 1700 * PSI_TO_PA)
        self.assertEqual(result.regime, "intermittent")
        self.assertAlmostEqual(result.no_slip_liquid_fraction, 0.507, places=3)
        self.assertAlmostEqual(result.froude, 3.81, places=2)
        self.assertAlmostEqual(result.liquid_holdup, 0.574, places=3)
        self.assertLess(abs(result.reynolds - 315000) / 315000, 0.005)
        self.assertLess(abs(result.no_slip_darcy_factor - 0.0155) / 0.0155, 0.02)

    def test_liquid_only_traverse_against_closed_form(self):
        # No free or dissolved gas, no water; oil viscosity and Bo constant.
        # The exact solution is a constant elevation + Darcy friction gradient.
        inputs = replace(WellInputs(), water_cut=0, producing_gor_scf_stb=0,
                         bubble_point_rs_scf_stb=0)
        q = 800
        d = inputs.tubing_id_in * IN_TO_M
        v = (q * BBL_TO_M3 * inputs.oil_fvf / SECONDS_PER_DAY) / (pi * d**2 / 4)
        density = inputs.oil_specific_gravity * 1000 / inputs.oil_fvf
        reynolds = density * v * d / (inputs.oil_viscosity_cp / 1000)
        roughness = inputs.roughness_in / inputs.tubing_id_in
        factor = 1 / (-1.8 * log10((roughness / 3.7)**1.11 + 6.9 / reynolds))**2
        gradient = density * G + factor * density * v**2 / (2 * d)
        expected = inputs.wellhead_pressure_psia + gradient * inputs.tubing_length_ft * FT_TO_M / PSI_TO_PA
        actual, _ = pressure_traverse(q, inputs)
        self.assertAlmostEqual(actual, expected, places=7)

    def test_zero_free_gas_at_bubble_point(self):
        inputs = replace(WellInputs(), producing_gor_scf_stb=500)
        phase = phase_properties(800, inputs.bubble_point_psia * PSI_TO_PA, 330, inputs)
        self.assertEqual(phase.gas_rate_m3_s, 0)
        self.assertEqual(pressure_gradient(phase, 0.06, 0, 3200 * PSI_TO_PA).regime, "single-phase liquid")


class NumericalEdgeCases(TestCase):
    def setUp(self):
        self.inputs = WellInputs()
        self.ipr = VogelIPR.from_test(self.inputs)

    def test_bad_direct_inputs(self):
        for rate in (0, -1, float("nan"), float("inf")):
            with self.subTest(rate=rate), self.assertRaises(ValueError):
                pressure_traverse(rate, self.inputs)
        with self.assertRaises(ValueError):
            pressure_traverse(100, replace(self.inputs, segments=0))
        with self.assertRaises(ValueError):
            VogelIPR(3000, float("nan"))

    def test_undersaturated_scenario_rejected(self):
        with self.assertRaises(ValueError):
            solve_nodal(self.ipr.at_reservoir_pressure(3300), self.inputs)

    def test_acceleration_guard(self):
        phase = PhaseProperties(0.01, 10, 800, 1, 0.005, 0.00001, 0.025, 0)
        with self.assertRaises(UnreliableGradientError):
            pressure_gradient(phase, 0.05, 0, 100000)

    def test_no_false_root_at_discontinuity(self):
        def fake_vlp(q, inputs):
            residual = 10 if q < 600 else -10
            return self.ipr.pressure(q) - residual, []
        with patch("src.nodal_analysis.pressure_traverse", side_effect=fake_vlp):
            self.assertEqual(solve_nodal(self.ipr, self.inputs)[3], [])

    def test_unexpected_errors_are_not_hidden(self):
        with patch("src.nodal_analysis.pressure_traverse", side_effect=ValueError("unexpected")):
            with self.assertRaisesRegex(ValueError, "unexpected"):
                solve_nodal(self.ipr, self.inputs)

    def test_multiple_intersections_and_selection(self):
        # Artificial residual for solver testing, not a petroleum prediction.
        def fake_vlp(q, inputs):
            residual = -(q - 300) * (q - 1000) / 1000
            return self.ipr.pressure(q) - residual, []
        with patch("src.nodal_analysis.pressure_traverse", side_effect=fake_vlp):
            points = solve_nodal(self.ipr, self.inputs)[3]
        self.assertEqual(len(points), 2)
        self.assertFalse(points[0].downward_crossing)
        self.assertTrue(points[1].downward_crossing)
        self.assertAlmostEqual(preferred_point(points).oil_rate_stbd, 1000, places=5)

    def test_exact_tangent_sample_not_downward_crossing(self):
        root = float(np.linspace(0.005 * self.ipr.max_oil_rate_stbd, self.ipr.max_oil_rate_stbd, 101)[50])
        def fake_vlp(q, inputs):
            return self.ipr.pressure(q) + (q - root)**2 / 1000, []
        with patch("src.nodal_analysis.pressure_traverse", side_effect=fake_vlp):
            points = solve_nodal(self.ipr, self.inputs, samples=101)[3]
        self.assertEqual(len(points), 1)
        self.assertIsNone(preferred_point(points))

    def test_dense_scan_and_refined_traverse_agree(self):
        point = preferred_point(solve_nodal(self.ipr, self.inputs)[3])
        fine = preferred_point(solve_nodal(self.ipr, replace(self.inputs, segments=400), samples=400)[3])
        self.assertIsNotNone(fine)
        self.assertLess(abs(point.oil_rate_stbd - fine.oil_rate_stbd), 0.1)
        self.assertLess(abs(point.bottomhole_pressure_psia - fine.bottomhole_pressure_psia), 0.1)


class SensitivityChecks(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs = WellInputs()
        cls.ipr = VogelIPR.from_test(cls.inputs)
        cls.rows = run_sensitivity(cls.inputs, cls.ipr)

    def test_sensitivity_count_and_baseline_consistency(self):
        self.assertEqual(len(self.rows), 12)
        bases = [r for r in self.rows if r["is_base_case"]]
        self.assertEqual(len(bases), 3)
        self.assertEqual(len(self.rows) - len(bases), 9)
        for r in bases:
            self.assertAlmostEqual(r["oil_rate_stbd"], bases[0]["oil_rate_stbd"], places=6)

    def test_all_scenarios_close_pressure_balance(self):
        for r in self.rows:
            with self.subTest(parameter=r["parameter"], value=r["value"]):
                self.assertTrue(isfinite(r["oil_rate_stbd"]))
                self.assertEqual(r["intersections"], 1)
                self.assertLess(abs(r["pressure_residual_psi"]), 0.0001)
                self.assertEqual(r["invalid_vlp_samples"], 0)

    def test_all_scenarios_converge_at_refined_depth_grid(self):
        fields = {"Tubing ID (in)": "tubing_id_in",
                  "Wellhead pressure (psia)": "wellhead_pressure_psia"}
        for r in self.rows:
            value = r["value"]
            case = replace(self.inputs, segments=400)
            if r["parameter"] != "Reservoir pressure (psia)":
                case = replace(case, **{fields[r["parameter"]]: value})
            fine, _ = pressure_traverse(r["oil_rate_stbd"], case)
            # Check at the original solved rate; not a separate fine-grid root solve.
            with self.subTest(parameter=r["parameter"], value=r["value"]):
                self.assertLess(abs(fine - r["bottomhole_pressure_psia"]), 1.0)

    def test_edited_base_respects_model_domain(self):
        altered = replace(self.inputs, bubble_point_psia=3100,
                          wellhead_pressure_psia=175)
        # Stub root solving: exercise the scenario builder without running the model again.
        with patch("src.sensitivity.solve_nodal", return_value=([], [], [], [])) as solver:
            rows = run_sensitivity(altered, VogelIPR.from_test(altered))
        self.assertEqual(sum(r["is_base_case"] for r in rows), 3)
        for call in solver.call_args_list:
            ipr, inputs = call.args
            self.assertLessEqual(ipr.reservoir_pressure_psia, inputs.bubble_point_psia)
            self.assertGreaterEqual(inputs.producing_gor_scf_stb, inputs.bubble_point_rs_scf_stb)
