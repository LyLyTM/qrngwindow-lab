import unittest
from fractions import Fraction as F

from qrngwindowlab.core import (
    REJECT, AdaptivePolicy, FixedPolicy, OraclePolicy, binom_pmf,
    chosen_from_phat, estimate_p, expected_chosen, overextract_prob,
    phat_dist, safe_output, schedule_constant, schedule_drift,
    schedule_oscillate, schedule_step, simulate, window_stats,
)

LADDER = [(16, 16), (32, 32), (64, 64)]


class TestSafeOutput(unittest.TestCase):
    def test_fair_source(self):
        for n in (1, 8, 64):
            self.assertEqual(safe_output(n, F(1, 2)), n)

    def test_dead_source(self):
        self.assertEqual(safe_output(64, F(1)), 0)

    def test_known_values(self):
        self.assertEqual(safe_output(16, F(3, 4)), 6)
        self.assertEqual(safe_output(64, F(3, 4)), 26)
        self.assertEqual(safe_output(64, F(5, 8)), 43)

    def test_inequality_boundary(self):
        for n, p in [(64, F(3, 4)), (32, F(5, 8)), (100, F(7, 10))]:
            m = safe_output(n, p)
            self.assertLessEqual(F(2) ** m * p ** n, 1)
            self.assertGreater(F(2) ** (m + 1) * p ** n, 1)

    def test_monotone_in_p(self):
        vals = [safe_output(64, F(k, 16)) for k in range(8, 17)]
        self.assertEqual(vals, sorted(vals, reverse=True))


class TestEstimate(unittest.TestCase):
    def test_phat_at_least_half(self):
        for k in range(17):
            self.assertGreaterEqual(estimate_p(k, 16), F(1, 2))

    def test_phat_dist_sums_to_one(self):
        for w, p in [(16, F(3, 4)), (64, F(1, 2))]:
            self.assertEqual(sum(pk for _, pk in phat_dist(w, p)), 1)

    def test_binom_pmf_sums_to_one(self):
        self.assertEqual(sum(binom_pmf(20, F(3, 10))), 1)

    def test_phat_biased_up_at_fair(self):
        e = sum(pk * ph for ph, pk in phat_dist(8, F(1, 2)))
        self.assertGreater(e, F(1, 2))


class TestWindowStats(unittest.TestCase):
    def test_stationary_flag_grows_with_w(self):
        flags = [overextract_prob(w, w, F(3, 4), F(3, 4))
                 for w in (8, 32, 128)]
        self.assertLess(flags[0], flags[1])
        self.assertLess(flags[1], flags[2])
        self.assertLess(flags[2], F(1, 2))

    def test_correction_reduces_flag(self):
        f0 = overextract_prob(64, 64, F(3, 4), F(3, 4), 0)
        f6 = overextract_prob(64, 64, F(3, 4), F(3, 4), 6)
        self.assertLess(f6, f0)

    def test_stale_estimate_almost_sure_flag(self):
        f = overextract_prob(64, 64, F(1, 2), F(3, 4), 6)
        self.assertGreater(f, F(99, 100))

    def test_accepted_plus_flagged_accounting(self):
        acc, flag, excess = window_stats(32, 32, F(5, 8), F(3, 4), 2)
        self.assertGreaterEqual(acc, 0)
        self.assertTrue(F(0) <= flag <= 1)
        self.assertGreaterEqual(excess, 0)

    def test_reject_never_flags(self):
        acc, flag, _ = window_stats(64, 64, F(1, 2), F(7, 8), REJECT)
        self.assertEqual((acc, flag), (0, 0))


class TestPolicies(unittest.TestCase):
    def test_oracle_never_flags(self):
        r = simulate(OraclePolicy(64),
                     schedule_step(F(1, 2), F(3, 4), 6, 12, lag=2))
        self.assertEqual(r["flagged"], 0)
        self.assertEqual(r["accepted"], 6 * 64 + 6 * 26)

    def test_fixed_consumed(self):
        r = simulate(FixedPolicy(64, 64), schedule_constant(F(3, 4), 12))
        self.assertEqual(r["consumed"], 12 * 64)

    def test_adaptive_consumes_less_when_heterogeneous(self):
        sched = schedule_step(F(1, 2), F(3, 4), 6, 12, lag=1)
        fixed = simulate(FixedPolicy(64, 64, base=6), sched)
        adapt = simulate(AdaptivePolicy(LADDER, F(1, 16), base=6,
                                        correction=8), sched)
        self.assertLess(adapt["consumed"], fixed["consumed"])
        self.assertLess(adapt["flagged"], fixed["flagged"])

    def test_adaptive_rate_wins_on_step_loses_stationary(self):
        step = schedule_step(F(1, 2), F(3, 4), 6, 12, lag=1)
        stat = schedule_constant(F(3, 4), 12)
        pol = lambda: AdaptivePolicy(LADDER, F(1, 16), base=6, correction=8)
        for sched, adapt_wins in [(step, True), (stat, False)]:
            fixed = simulate(FixedPolicy(64, 64, base=6), sched)
            adapt = simulate(pol(), sched)
            rate_f = fixed["accepted"] / fixed["consumed"]
            rate_a = adapt["accepted"] / adapt["consumed"]
            self.assertEqual(rate_a > rate_f, adapt_wins)

    def test_lag_increases_excess(self):
        excess = []
        for lag in (0, 1, 2):
            r = simulate(FixedPolicy(64, 64, base=6),
                         schedule_step(F(1, 2), F(3, 4), 6, 12, lag=lag))
            excess.append(r["excess"])
        self.assertLess(excess[0], excess[1])
        self.assertLess(excess[1], excess[2])

    def test_tiny_tau_collapses_windows(self):
        stat = schedule_constant(F(3, 4), 12)
        small = simulate(AdaptivePolicy(LADDER, F(1, 64), base=6,
                                        correction=8), stat)
        large = simulate(AdaptivePolicy(LADDER, F(1, 4), base=6,
                                        correction=8), stat)
        self.assertLess(small["consumed"], large["consumed"])

    def test_schedules_shape(self):
        self.assertEqual(len(schedule_drift(F(1, 2), F(3, 4), 12)), 12)
        self.assertEqual(len(schedule_oscillate(F(1, 2), F(3, 4), 2, 12)), 12)
        self.assertEqual(schedule_drift(F(1, 2), F(3, 4), 12)[-1],
                         (F(3, 4), F(3, 4)))

    def test_chosen_decreases_with_correction(self):
        vals = [expected_chosen(64, 64, F(3, 4), c) for c in (0, 4, 8)]
        self.assertGreater(vals[0], vals[1])
        self.assertGreater(vals[1], vals[2])

    def test_chosen_from_phat_floor_zero(self):
        self.assertEqual(chosen_from_phat(F(1, 2), 64, REJECT), 0)


if __name__ == "__main__":
    unittest.main()
