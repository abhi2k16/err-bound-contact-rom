import unittest

import numpy as np

from contact_rom.calibration_study import threshold
from contact_rom.circuit_breaker import evaluate_breaker
from contact_rom.config import Config
from contact_rom.metrics import fallback_reasons


class ScreeningTests(unittest.TestCase):
    def setUp(self):
        self.cfg = Config()
        self.entry = {"eta_adm": np.zeros(1), "res_red": np.zeros(1),
                      "ok": np.ones(1), "err_energy": np.ones(1)}

    def test_zero_indicator_failure_disables_minimum_and_hybrid(self):
        for rule in ("min09", "hybrid"):
            tau = threshold(rule, self.entry, "eta_adm", self.cfg, 0.1)
            self.assertEqual(fallback_reasons(self.entry, "eta_adm", tau, self.cfg)[0], "zero_validation")

    def test_empty_calibration_depends_on_rule(self):
        self.entry["err_energy"][:] = 0
        self.assertTrue(np.isnan(threshold("min09", self.entry, "eta_adm", self.cfg, 0.1)))
        self.assertEqual(threshold("hybrid", self.entry, "eta_adm", self.cfg, 0.1), 0.1)

    def test_failed_status_large_residual_or_nonfinite_values_trigger_fallback(self):
        for key, value in (("ok", 0), ("res_red", 1e-5), ("res_red", np.nan),
                           ("eta_adm", np.nan), ("finite_fields", 0)):
            with self.subTest(key=key, value=value):
                entry = {**self.entry, key: np.array([value])}
                self.assertNotEqual(fallback_reasons(entry, "eta_adm", 1, self.cfg)[0], "accepted")

    def test_full_fallback_pays_both_solves(self):
        entry = {**self.entry, **{k: np.array([1.0]) for k in ("t_proj", "t_online", "t_eta")}}
        result = evaluate_breaker(entry, "eta_adm", np.nan, 10.0, self.cfg)
        self.assertEqual(result["speedup"], 10 / 13)
        self.assertEqual(result["n_uncalibrated"], 1)
