"""Run the 2026–27 Problem 2 closed-network experiments."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from constants import FIGURES_DIR, LAMBDA, NODE_TO_INDEX, NODES, RESULTS_DIR
from plotting import save_figure
from problem2_many_particles import (
    ctmc_components, simulate_node_count_runs, simulate_particle_return_runs,
    simulate_return_time, stationary_distribution,
)
from utils import confidence_interval_95, write_rows_csv, write_single_row_csv

SINGLE_RUNS = 20_000
PARTICLE_RUNS = 500
PARTICLES = 100
NODE_RUNS = 200
HORIZON = 60.0
SINGLE_SEED = 20262721
PARTICLE_SEED = 20262722
NODE_SEED = 20262723


def fmt(value):
    return f"{float(value):.10g}"


def main():
    omega, q, p = ctmc_components(LAMBDA)
    pi = stationary_distribution(q)
    start = NODE_TO_INDEX["a"]
    theory = 1.0 / (pi[start] * omega[start])
    cdf = np.cumsum(p, axis=1)
    cdf[:, -1] = 1.0

    rng = np.random.default_rng(SINGLE_SEED)
    single = np.array([simulate_return_time(start, omega, cdf, rng)
                       for _ in range(SINGLE_RUNS)])
    single_mean, _, single_se, single_low, single_high = confidence_interval_95(single)
    write_single_row_csv(RESULTS_DIR / "problem2_single_return.csv", {
        "seed": SINGLE_SEED, "runs": SINGLE_RUNS, "mean": fmt(single_mean),
        "standard_error": fmt(single_se), "ci95_low": fmt(single_low),
        "ci95_high": fmt(single_high), "theory": fmt(theory),
    })

    batches = simulate_particle_return_runs(
        PARTICLES, PARTICLE_RUNS, start, omega, p, PARTICLE_SEED)
    particle_mean, _, particle_se, particle_low, particle_high = confidence_interval_95(batches)
    write_single_row_csv(RESULTS_DIR / "problem2_particle_return.csv", {
        "seed": PARTICLE_SEED, "particles": PARTICLES, "batches": PARTICLE_RUNS,
        "mean_of_batch_means": fmt(particle_mean), "standard_error": fmt(particle_se),
        "ci95_low": fmt(particle_low), "ci95_high": fmt(particle_high),
        "single_mean": fmt(single_mean), "theory": fmt(theory),
    })

    times = np.arange(0.0, HORIZON + 0.25, 0.5)
    mean, std, final = simulate_node_count_runs(
        PARTICLES, HORIZON, times, NODE_RUNS, omega, p, NODE_SEED)
    trajectory_rows = [
        {"time": fmt(time), "node": node, "mean_count": fmt(mean[t, i]),
         "standard_error": fmt(std[t, i] / np.sqrt(NODE_RUNS))}
        for t, time in enumerate(times) for i, node in enumerate(NODES)
    ]
    write_rows_csv(RESULTS_DIR / "problem2_node_time_series.csv", trajectory_rows)
    final_mean = np.mean(final, axis=0)
    final_se = np.std(final, axis=0, ddof=1) / np.sqrt(NODE_RUNS)
    final_rows = [
        {"node": node, "time": fmt(HORIZON), "runs": NODE_RUNS,
         "seed": NODE_SEED, "mean_count": fmt(final_mean[i]),
         "standard_error": fmt(final_se[i]), "stationary_probability": fmt(pi[i]),
         "stationary_expected_count": fmt(PARTICLES * pi[i])}
        for i, node in enumerate(NODES)
    ]
    write_rows_csv(RESULTS_DIR / "problem2_node_final_counts.csv", final_rows)

    fig, ax = plt.subplots(figsize=(8, 4.8))
    for i, node in enumerate(NODES):
        ax.plot(times, mean[:, i], label=node)
    ax.set(xlabel="time", ylabel="mean number of particles",
           title="Problem 2: node counts, N = 100")
    ax.grid(alpha=0.25)
    ax.legend(ncol=5)
    save_figure(fig, FIGURES_DIR / "problem2_node_counts_over_time.png")

    fig, ax = plt.subplots(figsize=(7, 4.5))
    x = np.arange(len(NODES))
    ax.bar(x - 0.18, final_mean, 0.36, label="time 60 mean")
    ax.bar(x + 0.18, PARTICLES * pi, 0.36, label="stationary expectation")
    ax.set(xticks=x, xticklabels=NODES, xlabel="node", ylabel="particles",
           title="Problem 2: endpoint versus continuous-time stationarity")
    ax.grid(axis="y", alpha=0.25)
    ax.legend()
    save_figure(fig, FIGURES_DIR / "problem2_stationary_distribution_comparison.png")
    print("Problem 2 return theory:", fmt(theory))
    print("Single mean:", fmt(single_mean), "particle mean:", fmt(particle_mean))
    print("Endpoint mean:", [fmt(x) for x in final_mean])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
