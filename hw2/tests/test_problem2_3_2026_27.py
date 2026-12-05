"""Analytical and event-level checks for the new closed and open networks."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from constants import LAMBDA, LAMBDA_OPEN
from problem2_many_particles import ctmc_components, simulate_node_count_run, stationary_distribution
from problem3_open_network import fixed_rate_capacity, open_network_components, theoretical_loads
from run_problem3 import routing_with_feedback


class NetworkTests(unittest.TestCase):
    def test_closed_network_and_return_identity(self):
        omega, q, p = ctmc_components(LAMBDA)
        np.testing.assert_allclose(omega, [1.5, 1.5, 4 / 3, 1.5, 1.5])
        np.testing.assert_allclose(p, [
            [0, 2/3, 1/3, 0, 0], [0, 0, 1/3, 2/3, 0],
            [1/4, 0, 0, 3/4, 0], [0, 0, 0, 0, 1],
            [2/3, 0, 0, 1/3, 0],
        ])
        pi = stationary_distribution(q)
        np.testing.assert_allclose(pi, [8/39, 16/117, 5/39, 31/117, 31/117])
        self.assertAlmostEqual(1 / (pi[1] * omega[1]), 39 / 8)
        cdf = np.cumsum(p, axis=1)
        cdf[:, -1] = 1
        counts = simulate_node_count_run(100, 2, np.array([0., 1., 2.]),
                                         omega, cdf, np.random.default_rng(42))
        np.testing.assert_allclose(counts.sum(axis=1), 100)

    def test_open_traffic_and_routing_optimum(self):
        omega, routing, _ = open_network_components(LAMBDA_OPEN)
        np.testing.assert_allclose(omega, [3, 2, 1, 1.5, 2])
        self.assertAlmostEqual(routing[3, 1], 1/3)
        np.testing.assert_allclose(theoretical_loads(LAMBDA_OPEN, 1),
                                   [1, 4/5, 1/2, 9/10, 1])
        critical, bottleneck, _ = fixed_rate_capacity(LAMBDA_OPEN)
        self.assertAlmostEqual(critical, 5/3)
        self.assertEqual(bottleneck, 3)
        self.assertAlmostEqual(fixed_rate_capacity(routing_with_feedback(0))[0], 2)
        self.assertAlmostEqual(fixed_rate_capacity(routing_with_feedback(1/2))[0], 1.5)


if __name__ == "__main__":
    unittest.main()
