"""Discrete-time opinion dynamics for the 2026–27 Problem 1 graph.

Rows describe outgoing edges: P[i, j] is the weight node i assigns to j.
"""

from __future__ import annotations

from collections import deque
from math import gcd

import numpy as np


NODES = tuple(range(1, 8))
EDGES = (
    (1, 2), (1, 3), (2, 3), (3, 1), (3, 4),
    (4, 1), (4, 5), (4, 7), (5, 6), (5, 7),
    (6, 7), (7, 4), (7, 5),
)
REMOVE_B = ((3, 4), (7, 4))
REMOVE_C = ((4, 1), (5, 7), (7, 5))
INNATE = np.array([1., 0., -1., 1., 0., 2., -1.])


def weight_matrix(edges=EDGES):
    """Construct the seven-node unit-weight adjacency matrix."""
    weights = np.zeros((7, 7), dtype=float)
    for source, target in edges:
        if source not in NODES or target not in NODES or source == target:
            raise ValueError(f"invalid edge {(source, target)}")
        weights[source - 1, target - 1] = 1.0
    return weights


def remove_edges(weights, edges):
    """Remove directed edges from a copy, checking the requested edges exist."""
    result = np.array(weights, dtype=float, copy=True)
    for source, target in edges:
        if result[source - 1, target - 1] <= 0:
            raise ValueError(f"edge {(source, target)} is absent")
        result[source - 1, target - 1] = 0.0
    return result


def normalized_weights(weights):
    """Return row-stochastic P; every node must have an outgoing edge."""
    weights = np.asarray(weights, dtype=float)
    if weights.shape != (7, 7) or np.any(weights < 0):
        raise ValueError("expected a nonnegative 7-by-7 matrix")
    degree = weights.sum(axis=1)
    if np.any(degree == 0):
        raise ValueError("every node needs a positive outgoing weight")
    return weights / degree[:, None]


def stationary_weights(p):
    """Return the stationary row vector of an irreducible stochastic matrix."""
    p = np.asarray(p, dtype=float)
    n = len(p)
    system = p.T - np.eye(n)
    system[-1] = 1.0
    rhs = np.zeros(n)
    rhs[-1] = 1.0
    return np.linalg.solve(system, rhs)


def strongly_connected_components(weights):
    """Return SCCs as tuples of one-based node labels."""
    graph = [[j for j in range(7) if weights[i, j] > 0] for i in range(7)]
    index = 0
    indices = {}
    low = {}
    stack = []
    on_stack = set()
    components = []

    def visit(node):
        nonlocal index
        indices[node] = low[node] = index
        index += 1
        stack.append(node)
        on_stack.add(node)
        for nxt in graph[node]:
            if nxt not in indices:
                visit(nxt)
                low[node] = min(low[node], low[nxt])
            elif nxt in on_stack:
                low[node] = min(low[node], indices[nxt])
        if low[node] == indices[node]:
            component = []
            while True:
                item = stack.pop()
                on_stack.remove(item)
                component.append(item + 1)
                if item == node:
                    break
            components.append(tuple(sorted(component)))

    for node in range(7):
        if node not in indices:
            visit(node)
    return tuple(sorted(components))


def terminal_components(weights):
    """Return SCCs without edges leading outside the component."""
    components = strongly_connected_components(weights)
    return tuple(
        comp for comp in components
        if all(weights[node - 1, target - 1] == 0
               for node in comp for target in NODES if target not in comp)
    )


def component_period(weights, component):
    """Compute an SCC's period from gcd of depth differences on its edges."""
    indices = {node - 1 for node in component}
    root = next(iter(indices))
    depth = {root: 0}
    queue = deque([root])
    while queue:
        node = queue.popleft()
        for nxt in indices:
            if weights[node, nxt] > 0 and nxt not in depth:
                depth[nxt] = depth[node] + 1
                queue.append(nxt)
    period = 0
    for node in indices:
        for nxt in indices:
            if weights[node, nxt] > 0:
                period = gcd(period, depth[node] + 1 - depth[nxt])
    return abs(period)


def simulate_degroot(p, x0, steps):
    """Return x(0),...,x(steps) under x(t+1)=P x(t)."""
    values = np.empty((steps + 1, 7), dtype=float)
    values[0] = np.asarray(x0, dtype=float)
    for t in range(steps):
        values[t + 1] = p @ values[t]
    return values


def simulate_friedkin_johnsen(p, y, alpha, x0, steps):
    """Return FJ trajectories for a vector of node-specific stubbornness."""
    alpha = np.asarray(alpha, dtype=float)
    if alpha.shape != (7,) or np.any((alpha < 0) | (alpha > 1)):
        raise ValueError("alpha must contain seven values in [0, 1]")
    values = np.empty((steps + 1, 7), dtype=float)
    values[0] = np.asarray(x0, dtype=float)
    for t in range(steps):
        values[t + 1] = alpha * y + (1 - alpha) * (p @ values[t])
    return values


def friedkin_johnsen_fixed_point(p, y, alpha):
    """Solve the FJ fixed point when the solution is unique."""
    alpha = np.asarray(alpha, dtype=float)
    return np.linalg.solve(np.eye(7) - (1 - alpha)[:, None] * p, alpha * y)


def case_b_limit(x0):
    """Exact limit formula for graph b, ordered by nodes 1 through 7."""
    x = np.asarray(x0, dtype=float)
    left = (2 * x[0] + x[1] + 2 * x[2]) / 5
    right = (2 * x[4] + x[5] + 2 * x[6]) / 5
    return np.array([left, left, left, (left + 2 * right) / 3,
                     right, right, right])


def case_c_phase_values(x0):
    """Even-time limits on cyclic classes {4,6} and {5,7}."""
    x = np.asarray(x0, dtype=float)
    return (2 * x[3] + x[5]) / 3, (x[4] + 2 * x[6]) / 3


def case_c_cycle(p, x0):
    """Return the even and odd limiting states of the period-two graph.

    The terminal class retains its two phase averages. Transient nodes are
    determined by the fixed-point equation for P squared.
    """
    a, b = case_c_phase_values(x0)
    even = np.empty(7)
    even[[3, 5]] = a
    even[[4, 6]] = b
    squared = p @ p
    transient = [0, 1, 2]
    terminal = [3, 4, 5, 6]
    even[transient] = np.linalg.solve(
        np.eye(3) - squared[np.ix_(transient, transient)],
        squared[np.ix_(transient, terminal)] @ even[terminal],
    )
    return even, p @ even
