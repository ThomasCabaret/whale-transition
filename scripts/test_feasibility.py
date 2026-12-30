"""Independent checks for the time distribution and paired comparisons."""
import math
import unittest
from dataclasses import replace

import numpy as np

from compute_feasibility import Case, Group, cases, distribution, rates, solve


class CompletionTests(unittest.TestCase):
    def test_joint_range_and_single_target(self):
        baseline = Case()
        floor = cases()["joint_floor"]
        g, = baseline.groups
        self.assertEqual(floor, replace(baseline, groups=(Group(g.count, .8*g.B, .8*g.s),)))
        self.assertLess(solve(floor)["q99_gen"][1], baseline.budget)
        # A bound for establishment only, with the entire time window available.
        for routes, percent in ((1, 93.7), (2, 99.6)):
            (_, rate, _), = rates(baseline, (Group(1, routes, g.s),))
            self.assertAlmostEqual(-100*math.expm1(-rate*baseline.budget), percent, places=1)

    def test_one_stage_exact(self):
        for groups in (Case().groups, cases()["paired_easy"].groups):
            case = Case(groups=groups, layers=1)
            offset, step, cdf = distribution(case)
            for k in (100, 500, 1000, 2000, 4000):
                t = offset + step * k
                expected = math.prod(
                    (-math.expm1(-rate * max(0, t - spread))) ** n
                    for n, rate, spread in rates(case)
                )
                self.assertAlmostEqual(expected, cdf[k], places=9)

    def test_equal_stage_moments(self):
        case = Case()
        (n, rate, d), = rates(case)
        mean = case.layers * (d + sum(1 / i for i in range(1, n+1)) / rate)
        var = case.layers * sum(1 / i**2 for i in range(1, n+1)) / rate**2
        offset, step, cdf = distribution(case)
        mass = np.diff(cdf, prepend=0.)
        x = offset + step * np.arange(len(cdf))
        est = np.dot(x, mass)
        self.assertLessEqual(mean, est)
        self.assertLess(est - mean, case.layers * step)
        self.assertAlmostEqual(np.dot((x-est)**2, mass) / var, 1, delta=.0001)

    def test_grid_refinement(self):
        for name in ("reference", "paired_hard", "paired_easy", "clustered", "lower_N"):
            case = cases()[name]
            coarse, fine = solve(case, 10), solve(case, 5)
            for key in ("q99_gen", "p_finish"):
                self.assertLessEqual(coarse[key][0], fine[key][0] + 1e-10)
                self.assertGreaterEqual(coarse[key][1] + 1e-10, fine[key][1])

    def test_fixed_marginals(self):
        a, b = [cases()[key] for key in ("paired_easy", "paired_hard")]
        for attr in ("s", "B"):
            for case in (a, b):
                self.assertEqual(sum(g.count for g in case.groups), 200)
            self.assertEqual(sorted((getattr(g, attr), g.count) for g in a.groups),
                             sorted((getattr(g, attr), g.count) for g in b.groups))
        self.assertLess(solve(a)["q99_gen"][1], a.budget)
        self.assertGreater(solve(b)["q99_gen"][0], b.budget)

    def test_single_target_summed_wait(self):
        # The sum for two single-target stages is Erlang with shape 2.
        case = Case(groups=(Group(1, 300, .005),), layers=2)
        (_, rate, d), = rates(case)
        t = 2*d + 2/rate
        result = solve(replace(case, window=t * case.generation / 1e6))
        exact = 1 - 3 * math.exp(-2)
        lo, hi = result["p_finish"]
        self.assertLessEqual(lo, exact)
        self.assertLessEqual(exact, hi)

    def test_schedule_invariance(self):
        case = Case()
        base = solve(case)["q99_gen"]
        split = solve(replace(case, first_stage=case.groups))["q99_gen"]
        np.testing.assert_allclose(base, split, atol=1e-7)


if __name__ == "__main__":
    unittest.main()
