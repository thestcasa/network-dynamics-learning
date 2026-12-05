"""Run only the 2026–27 Problem 1 opinion-dynamics experiments.

Run from any directory: python hw2/src/run_problem1.py
"""

from __future__ import annotations

import json

import matplotlib.pyplot as plt
import numpy as np

from constants import DEFAULT_SEED, FIGURES_DIR, RESULTS_DIR
from plotting import save_figure
from problem1_opinion import (
    EDGES, INNATE, REMOVE_B, REMOVE_C, case_b_limit,
    case_c_cycle, case_c_phase_values, component_period, friedkin_johnsen_fixed_point,
    normalized_weights, remove_edges, simulate_degroot,
    simulate_friedkin_johnsen, stationary_weights, terminal_components,
    weight_matrix,
)
from utils import write_rows_csv


STEPS = 120
SEED = DEFAULT_SEED + 101


def as_json(values):
    """Store numeric vectors with enough digits for independent checks."""
    return json.dumps([float(value) for value in values])


def save_trajectory(name, values, title, references=()):
    """Plot all seven node opinions against discrete iteration number."""
    fig, ax = plt.subplots(figsize=(8, 4.8))
    times = np.arange(len(values))
    for index in range(7):
        ax.plot(times, values[:, index], label=str(index + 1), linewidth=1.5)
    for reference in references:
        ax.axhline(reference, color="black", linewidth=0.8, linestyle="--")
    ax.set_xlabel("iteration t")
    ax.set_ylabel("opinion")
    ax.set_title(title)
    ax.grid(True, alpha=0.25)
    ax.legend(title="node", ncol=7)
    path = FIGURES_DIR / name
    save_figure(fig, path)
    return str(path.name)


def main():
    rng = np.random.default_rng(SEED)
    x0s = [rng.uniform(-2, 2, size=7) for _ in range(2)]
    base = weight_matrix()
    case_b = remove_edges(base, REMOVE_B)
    case_c = remove_edges(base, REMOVE_C)
    p = normalized_weights(base)
    pb = normalized_weights(case_b)
    pc = normalized_weights(case_c)
    rows = []

    pi = stationary_weights(p)
    for run, x0 in enumerate(x0s, 1):
        target = float(pi @ x0)
        trajectory = simulate_degroot(p, x0, STEPS)
        rows.append(dict(problem="1a", case=f"random_{run}", seed=SEED,
                         initial=as_json(x0), predicted=as_json(np.repeat(target, 7)),
                         final=as_json(trajectory[-1]),
                         max_error=float(np.max(np.abs(trajectory[-1] - target))),
                         figure=save_trajectory(f"problem1_a_{run}.png", trajectory,
                                                "1(a): base graph consensus", [target])))

    for run, x0 in enumerate(x0s, 1):
        target = case_b_limit(x0)
        trajectory = simulate_degroot(pb, x0, STEPS)
        rows.append(dict(problem="1b", case=f"random_{run}", seed=SEED,
                         initial=as_json(x0), predicted=as_json(target),
                         final=as_json(trajectory[-1]),
                         max_error=float(np.max(np.abs(trajectory[-1] - target))),
                         figure=save_trajectory(f"problem1_b_{run}.png", trajectory,
                                                "1(b): two terminal classes", target[[0, 3, 4]])))

    # A generic initial state oscillates; the equal-phase example converges.
    equal_phase = x0s[0].copy()
    equal_phase[3:] = 0.5
    for label, x0 in (("periodic", x0s[0]), ("convergent", equal_phase)):
        a, b = case_c_phase_values(x0)
        even, odd = case_c_cycle(pc, x0)
        trajectory = simulate_degroot(pc, x0, STEPS)
        rows.append(dict(problem="1c", case=label, seed=SEED,
                         initial=as_json(x0),
                         predicted=json.dumps({"even": list(map(float, even)),
                                               "odd": list(map(float, odd))}),
                         final=as_json(trajectory[-1]),
                         max_error=float(np.max(np.abs(trajectory[-1] - even))),
                         figure=save_trajectory(f"problem1_c_{label}.png", trajectory,
                                                f"1(c): {label} terminal class", [a, b])))

    for label, alpha in (("all_02", np.full(7, 0.2)),
                         ("node6_03", np.array([0, 0, 0, 0, 0, 0.3, 0]))):
        target = friedkin_johnsen_fixed_point(pc, INNATE, alpha)
        part = "1d" if label == "all_02" else "1e"
        for run, x0 in enumerate(x0s, 1):
            steps = 600 if part == "1e" else STEPS
            trajectory = simulate_friedkin_johnsen(pc, INNATE, alpha, x0, steps)
            rows.append(dict(problem=part, case=f"{label}_{run}", seed=SEED,
                             initial=as_json(x0), predicted=as_json(target),
                             final=as_json(trajectory[-1]),
                             max_error=float(np.max(np.abs(trajectory[-1] - target))),
                             figure=save_trajectory(f"problem1_{part}_{run}.png", trajectory,
                                                    f"{part}: Friedkin–Johnsen", target)))

    output = RESULTS_DIR / "problem1_2026_27_summary.csv"
    write_rows_csv(output, rows)
    print(f"Problem 1 complete: {output}")
    print(f"Directed edges: {EDGES}")
    print(f"Base stationary weights: {as_json(pi)}")
    print(f"Case b terminal classes: {terminal_components(case_b)}")
    print(f"Case c terminal classes: {terminal_components(case_c)}")
    print(f"Case c terminal period: {component_period(case_c, (4, 5, 6, 7))}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
