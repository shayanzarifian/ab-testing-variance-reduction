"""Independent checks of the estimators and sample size planning."""

import unittest
from math import erfc, sqrt

import numpy as np

from power_grid import CORRELATIONS, required_size
from simulate import estimate, generate_users


class AnalysisTests(unittest.TestCase):
    def test_against_ols(self):
        rng = np.random.default_rng(37)
        for n in (4, 31, 5000):
            treatment = np.repeat([0., 1.], n)
            for rho in CORRELATIONS:
                pre, outcome = generate_users(rng, 2, n, rho)
                fitted = estimate(pre, outcome)
                for trial in range(2):
                    # Apply the effect to observations, independently of the shortcut.
                    y = outcome[trial].ravel() + 0.4 * treatment
                    design = np.column_stack((np.ones(2*n), treatment, pre[trial].ravel()))
                    for k, (effects, errors) in enumerate(fitted, start=2):
                        x = design[:, :k]
                        beta, rss, _, _ = np.linalg.lstsq(x, y, rcond=None)
                        variance = rss.item() / (2*n - k)
                        se = sqrt(variance * np.linalg.inv(x.T @ x)[1, 1])
                        self.assertAlmostEqual(effects[trial] + 0.4, beta[1], places=10)
                        self.assertAlmostEqual(errors[trial], se, places=10)

    def test_minimum_sample_sizes(self):
        for rho, expected in zip(CORRELATIONS, (9812, 8929, 7359, 5004, 1865)):
            variance = 100 * (1 - rho**2)
            n = required_size(variance)
            self.assertEqual(n, expected)
            for size in (n - 1, n):
                shift = 0.4 * sqrt(size / (2 * variance))
                power = sum(erfc((1.959963984540054 + sign * shift) / sqrt(2))
                            for sign in (-1, 1)) / 2
                self.assertEqual(power >= 0.80, size == n)
