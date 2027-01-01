import math
import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from seqe_guard import (  # noqa: E402
    SeqEGuard,
    bonferroni_rejections,
    holm_rejections,
    kappa_calibrator,
    log_calibrator,
    threshold_calibrator,
)


class TestSeqEGuard(unittest.TestCase):
    def test_paper_example_2(self):
        g = SeqEGuard(0.05)
        for _ in range(300):
            g.observe_e(0.9, include=False)
        for _ in range(700):
            g.observe_e(1.1, include=True)
        self.assertEqual(g.bound, 337)  # paper states >= 306
        self.assertAlmostEqual(g.fdp_upper_bound(), 1 - 337 / 700)

    def test_single_and_drag(self):
        g = SeqEGuard(0.05)
        self.assertEqual(g.observe_e(20.0, include=True), 1)
        g = SeqEGuard(0.05)
        g.observe_e(0.01, include=False)
        self.assertEqual(g.observe_e(10.0, include=True), 0)
        self.assertEqual(g.observe_e(10.0, include=True), 0)

    def test_calibrators(self):
        k = kappa_calibrator(0.5)
        self.assertAlmostEqual(math.exp(k(0.01)), 5.0)
        self.assertEqual(k(0.0), math.inf)
        self.assertAlmostEqual(math.exp(log_calibrator(math.exp(-1))), 1.0)
        self.assertAlmostEqual(math.exp(threshold_calibrator(0.05)(0.05)), 20.0)
        with self.assertRaises(ValueError):
            kappa_calibrator(1.0)
        with self.assertRaises(ValueError):
            k(1.1)

    def test_subset_post_hoc_and_errors(self):
        g = SeqEGuard(0.05)
        for i, e in enumerate([0.5, 30.0, 0.9, 25.0, 1.2, 40.0, 0.1]):
            g.observe_e(e, include=(i % 2 == 1))
        self.assertEqual(g.true_discovery_lower_bound([1, 3, 5]), g.bound)
        self.assertEqual(g.true_discovery_lower_bound([1]), 0)
        self.assertEqual(g.true_discovery_lower_bound([1, 3]), 1)
        with self.assertRaises(IndexError):
            g.true_discovery_lower_bound([7])
        with self.assertRaises(ValueError):
            g.true_discovery_lower_bound([1, 1])

    def test_zero_freezes(self):
        g = SeqEGuard(0.05)
        self.assertEqual(g.observe_e(100.0, include=True), 1)
        self.assertEqual(g.observe_e(0.0, include=True), 1)
        self.assertEqual(g.observe_log_e(1000.0, include=True), 1)

    def test_bonferroni_holm(self):
        ps = [0.009, 0.011, 0.5, 0.6, 0.7]
        self.assertEqual(bonferroni_rejections(ps, 0.05), 1)
        self.assertEqual(holm_rejections(ps, 0.05), 2)

    def test_null_validity_simulation(self):
        rng = random.Random(20261227)
        reps, violations = 2000, 0
        for _ in range(reps):
            g = SeqEGuard(0.05)
            cal = kappa_calibrator(0.5)
            for _ in range(200):
                p = rng.random()
                g.observe_p(p, cal, include=p < 0.25)
            violations += g.bound > 0
        rate = violations / reps
        print(f"python null violation rate {rate:.4} (alpha=0.05)")
        self.assertLessEqual(rate, 0.07)


if __name__ == "__main__":
    unittest.main()

class TestGuard(unittest.TestCase):
    def test_guarded_formula_and_validation(self):
        from seqe_guard import guarded_e, guarded_log_e, DEFAULT_GUARD_EPS
        self.assertEqual(DEFAULT_GUARD_EPS, 0.0089)
        self.assertEqual(guarded_e(0.0, 0.01), 0.01)
        self.assertAlmostEqual(guarded_e(100.0, 0.01), 99.01, places=12)
        self.assertEqual(guarded_log_e(-math.inf, 0.01), math.log(0.01))
        self.assertEqual(guarded_log_e(math.inf, 0.01), math.inf)
        for bad in (0.0, 1.0, -0.5, math.nan, math.inf):
            with self.assertRaises(ValueError):
                guarded_e(1.0, bad)

    def test_guard_precision_matches_rust(self):
        # Same cases as the Rust crate's guard_keeps_full_precision_for_tiny_eps
        # (references from 60-digit decimal arithmetic).
        from seqe_guard import guarded_log_e
        for eps, log_e, want in ((1e-15, -1e-3, -0.000999999999999999),
                                 (1e-12, 5.0, 4.999999999999007)):
            got = guarded_log_e(log_e, eps)
            self.assertLessEqual(abs(got - want), 1e-15 * abs(want))

    def test_zero_freezes_unguarded_and_guarded_survives(self):
        g = SeqEGuard(0.05)
        self.assertEqual(g.observe_e(100.0, True), 1)
        self.assertEqual(g.observe_e(0.0, True), 1)
        self.assertEqual(g.observe_e(1000.0, True), 1)
        self.assertEqual(g.observe_e(1000.0, True), 1)
        g = SeqEGuard(0.05)
        self.assertEqual(g.observe_e_guarded(100.0, 0.01, True), 1)
        self.assertEqual(g.observe_e_guarded(0.0, 0.01, True), 1)
        self.assertTrue(math.isfinite(g.active_log_product()))
        self.assertEqual(g.observe_e_guarded(1000.0, 0.01, True), 1)
        self.assertEqual(g.observe_e_guarded(1000.0, 0.01, True), 2)
