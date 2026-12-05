"""Analytical regression checks for the 2026–27 Problem 1."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from problem1_opinion import (
    EDGES, INNATE, REMOVE_B, REMOVE_C, case_b_limit, case_c_cycle,
    component_period, friedkin_johnsen_fixed_point, normalized_weights,
    remove_edges, simulate_degroot, simulate_friedkin_johnsen,
    stationary_weights, terminal_components, weight_matrix,
)


class Problem1Tests(unittest.TestCase):
    def setUp(self):
        self.weights = weight_matrix()
        self.x0 = np.array([1., -2., 3., 4., -1., 2., 0.])

    def test_graph_and_base_consensus(self):
        self.assertEqual(len(EDGES), 13)
        self.assertEqual(int(self.weights.sum()), 13)
        p = normalized_weights(self.weights)
        np.testing.assert_allclose(p.sum(axis=1), 1.)
        self.assertEqual(terminal_components(self.weights), ((1, 2, 3, 4, 5, 6, 7),))
        self.assertEqual(component_period(self.weights, tuple(range(1, 8))), 1)
        pi = stationary_weights(p)
        np.testing.assert_allclose(pi, np.array([4, 2, 4, 6, 6, 3, 8]) / 33)
        np.testing.assert_allclose(simulate_degroot(p, self.x0, 120)[-1], pi @ self.x0,
                                   atol=1e-10)

    def test_case_b_two_limits_and_node_four_initial_is_forgotten(self):
        weights = remove_edges(self.weights, REMOVE_B)
        self.assertEqual(terminal_components(weights), ((1, 2, 3), (5, 6, 7)))
        self.assertEqual(component_period(weights, (1, 2, 3)), 1)
        self.assertEqual(component_period(weights, (5, 6, 7)), 1)
        p = normalized_weights(weights)
        target = case_b_limit(self.x0)
        changed = self.x0.copy()
        changed[3] = 1000.
        np.testing.assert_allclose(case_b_limit(changed), target)
        np.testing.assert_allclose(simulate_degroot(p, self.x0, 120)[-1], target,
                                   atol=1e-10)

    def test_case_c_periodic_and_convergent_initial_conditions(self):
        weights = remove_edges(self.weights, REMOVE_C)
        self.assertEqual(terminal_components(weights), ((4, 5, 6, 7),))
        self.assertEqual(component_period(weights, (4, 5, 6, 7)), 2)
        p = normalized_weights(weights)
        even, odd = case_c_cycle(p, self.x0)
        trajectory = simulate_degroot(p, self.x0, 120)
        np.testing.assert_allclose(trajectory[-1], even, atol=1e-10)
        np.testing.assert_allclose(trajectory[-2], odd, atol=1e-10)
        self.assertGreater(np.max(np.abs(even - odd)), 0.1)
        equal = self.x0.copy()
        equal[3:] = 0.5
        even, odd = case_c_cycle(p, equal)
        np.testing.assert_allclose(even, odd, atol=1e-12)

    def test_friedkin_johnsen_limits(self):
        p = normalized_weights(remove_edges(self.weights, REMOVE_C))
        alpha = np.full(7, 0.2)
        fixed = friedkin_johnsen_fixed_point(p, INNATE, alpha)
        np.testing.assert_allclose(fixed, [241/979, 452/8811, 565/8811,
                                           41/99, 40/99, 50/99, 13/99])
        np.testing.assert_allclose(simulate_friedkin_johnsen(
            p, INNATE, alpha, self.x0, 120)[-1], fixed, atol=1e-9)
        alpha = np.array([0., 0., 0., 0., 0., 0.3, 0.])
        fixed = friedkin_johnsen_fixed_point(p, INNATE, alpha)
        np.testing.assert_allclose(fixed, 2., atol=1e-12)
        np.testing.assert_allclose(simulate_friedkin_johnsen(
            p, INNATE, alpha, self.x0, 600)[-1], fixed, atol=1e-8)


if __name__ == "__main__":
    unittest.main()
