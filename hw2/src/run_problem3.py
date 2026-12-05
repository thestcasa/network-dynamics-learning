"""Run the 2026–27 Problem 3 open-network experiments."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from constants import DEFAULT_SEED, FIGURES_DIR, LAMBDA_OPEN, NODES, RESULTS_DIR
from plotting import save_figure
from problem3_open_network import (
    fixed_rate_capacity, open_network_components, simulate_open_network,
    simulate_replicates, theoretical_loads,
)
from utils import write_rows_csv, write_single_row_csv

PROPORTIONAL_SEED = DEFAULT_SEED + 300
FIXED_SEED = DEFAULT_SEED + 301
ABOVE_SEED = DEFAULT_SEED + 302
ABOVE_RUNS = 12
ABOVE_LAMBDA = 1.75


def fmt(value):
    return f"{float(value):.10g}"


def sampled_times(horizon, step):
    return np.arange(0.0, horizon + step / 2.0, step)


def save_counts(path, times, counts, arrival_rate, service_mode, seed, replicate=None):
    rows = [
        {"time": fmt(time), "node": node, "count": fmt(counts[t, i]),
         "lambda": fmt(arrival_rate), "mode": service_mode, "seed": seed,
         "replicate": "" if replicate is None else replicate}
        for t, time in enumerate(times) for i, node in enumerate(NODES)
    ]
    write_rows_csv(RESULTS_DIR / path, rows)


def plot_counts(path, times, counts, title, ylabel="number of particles"):
    fig, ax = plt.subplots(figsize=(8, 4.8))
    for i, node in enumerate(NODES):
        ax.plot(times, counts[:, i], label=node, linewidth=1.5)
    ax.set(xlabel="time", ylabel=ylabel, title=title)
    ax.grid(alpha=0.25)
    ax.legend(ncol=5)
    save_figure(fig, FIGURES_DIR / path)


def routing_with_feedback(p):
    """Keep omega_c=3/2 while varying c's fraction routed to a."""
    matrix = LAMBDA_OPEN.copy()
    matrix[3, 1] = 1.5 * p
    matrix[3, 4] = 1.5 * (1 - p)
    return matrix


def main():
    omega, _, cdf = open_network_components(LAMBDA_OPEN)
    capacity, bottleneck, ratios = fixed_rate_capacity(LAMBDA_OPEN, omega)
    loads = theoretical_loads(LAMBDA_OPEN, 1.0)
    assert np.allclose(loads, [1, 0.8, 0.5, 0.9, 1])
    assert np.isclose(capacity, 5 / 3) and bottleneck == 3

    proportional_times = sampled_times(60.0, 0.1)
    proportional = simulate_open_network(
        100.0, 60.0, proportional_times, omega, cdf, "proportional",
        np.random.default_rng(PROPORTIONAL_SEED))
    save_counts("problem3_proportional_lambda100.csv", proportional_times,
                proportional.counts, 100.0, "proportional", PROPORTIONAL_SEED)
    plot_counts("problem3_proportional_lambda100.png", proportional_times,
                proportional.counts, "Problem 3: proportional service, lambda = 100")

    fixed_times = sampled_times(3000.0, 2.0)
    fixed = simulate_open_network(
        1.5, 3000.0, fixed_times, omega, cdf, "fixed",
        np.random.default_rng(FIXED_SEED))
    save_counts("problem3_fixed_lambda1_5.csv", fixed_times, fixed.counts,
                1.5, "fixed", FIXED_SEED)
    plot_counts("problem3_fixed_lambda1_5.png", fixed_times, fixed.counts,
                "Problem 3: fixed service, lambda = 1.5")

    above_times = sampled_times(3000.0, 2.0)
    above = simulate_replicates(
        ABOVE_LAMBDA, 3000.0, above_times, omega, cdf,
        "fixed", ABOVE_RUNS, ABOVE_SEED)
    mean_above = np.mean([result.counts for result in above], axis=0)
    save_counts("problem3_fixed_above_threshold.csv", above_times, mean_above,
                ABOVE_LAMBDA, "fixed_mean", ABOVE_SEED)
    plot_counts("problem3_fixed_above_threshold.png", above_times, mean_above,
                "Problem 3: fixed service above threshold, lambda = 1.75",
                "mean number of particles")
    half = len(above_times) // 2
    slopes = np.array([
        [np.polyfit(above_times[half:], result.counts[half:, i], 1)[0]
         for i in range(len(NODES))]
        for result in above
    ])
    above_rows = [
        {"node": node, "lambda": fmt(ABOVE_LAMBDA), "horizon": 3000,
         "replicates": ABOVE_RUNS, "seed": ABOVE_SEED,
         "mean_final_count": fmt(mean_above[-1, i]),
         "mean_second_half_slope": fmt(np.mean(slopes[:, i]))}
        for i, node in enumerate(NODES)
    ]
    write_rows_csv(RESULTS_DIR / "problem3_above_threshold_summary.csv", above_rows)

    routing_rows = []
    for p in (0.0, 1/6, 1/3, 1/2, 1.0):
        matrix = routing_with_feedback(p)
        critical, limiting, _ = fixed_rate_capacity(matrix)
        routing_rows.append({"feedback_fraction": fmt(p),
                             "critical_input_rate": fmt(critical),
                             "first_bottleneck": NODES[limiting]})
    write_rows_csv(RESULTS_DIR / "problem3_routing_capacity.csv", routing_rows)
    write_single_row_csv(RESULTS_DIR / "problem3_theory.csv", {
        "omega": repr(list(map(float, omega))),
        "traffic_per_unit_lambda": repr(list(map(float, loads))),
        "critical_input_rate": fmt(capacity),
        "first_bottleneck": NODES[bottleneck],
        "proportional_critical_input_rate": "unbounded",
        "optimized_feedback_fraction": 0,
        "optimized_critical_input_rate": 2,
    })
    print("Problem 3 capacity:", fmt(capacity), "bottleneck:", NODES[bottleneck])
    print("Above-threshold slopes:", [fmt(x) for x in np.mean(slopes, axis=0)])
    print("Routing capacities:", routing_rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
