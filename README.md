# Network Dynamics and Learning Homeworks

This repository contains the Python implementations used for the three Network Dynamics and Learning homeworks at Politecnico di Torino.

The code supports the submitted homework reports. The PDF reports are submitted separately and are meant to be readable independently of the code.

## Contents

The assignments cover:

- **HW1**: network flows, centrality measures, shortest paths, maximum flow, social optimum, Wardrop equilibrium, and tolls.
- **HW2**: continuous-time random walks, French-DeGroot opinion dynamics, particle/node-perspective simulations, and open queueing-style networks.
- **HW3**: SIR epidemic simulations, preferential attachment graphs, vaccination dynamics, H1N1 parameter estimation, and network games/best-response dynamics.

## Repository structure

The repository is organized by homework:

```text
network-dynamics-learning/
├── hw1/
│   ├── data/
│   ├── src/
│   ├── figures/
│   └── results/
├── hw2/
│   ├── data/
│   ├── src/
│   ├── figures/
│   └── results/
├── hw3/
│   ├── data/
│   ├── src/
│   ├── figures/
│   └── results/
├── requirements.txt
└── README.md
```

The `src/` folders contain executable scripts and helper modules. The `data/` folders contain the official assignment files and input data. In HW1, the traffic assignment scripts require `.mat` input files inside `hw1/data/`.

## Environment setup

Create a virtual environment from the repository root:

```bash
python -m venv .venv
```

Activate it on Windows PowerShell:

```powershell
.\.venv\Scripts\Activate.ps1
```

Activate it on Linux/macOS:

```bash
source .venv/bin/activate
```

Install the dependencies:

```bash
pip install -r requirements.txt
```

## How to run the code

Run each homework from its own folder. This avoids path issues because scripts may read from local `data/` folders and write to local `figures/` and `results/` folders.

### Homework 1

**2026/27 adaptation (branch `hw1-2026-27`):** The network-flow exercise uses
capacities `[2, 2, 2, 2, 3, 1]` and forbids a direct added `o -> d` link.
The consistent optimal added link is `e7: o -> c`. For integer extra budgets,
the verified throughput formulas are `4 + floor(x/2)` without and
`5 + floor(x/2)` with a new link. The 2025/26 baseline remains in `main`.
The source script regenerates three CSVs and two PNG figures.
The 2026/27 homework is submitted individually by Alessandro Casadei. The report acknowledges that its 2025/26 baseline was jointly developed with Gabriele Adorni.
The 2026/27 report source is `hw1/hw1_2026_27.tex`; its two Exercise 1
plots are generated from version-controlled PGFPlots files in `hw1/figures/`.
Compile from `hw1/` with `pdflatex hw1_2026_27.tex` (twice for references).
The old 2025/26 Exercise 1 PNG plots are intentionally not carried on this branch.
Run `python -m unittest discover hw1/tests` from the repository root to
check network capacities, admissible arcs, and constructive allocations.

**Traffic data verification:** the four 2026/27 course files (`flow.mat`,
`capacities.mat`, `traffic.mat`, and `traveltime.mat`) were compared
byte-for-byte against their 2025/26 counterparts and are identical. Exercise 3
therefore retains the previous numerical results. Before submission, verify
that the report's author list and contribution statement reflect the actual
collaboration.


Main scripts:

- `hw1/src/run_problem1.py`
- `hw1/src/run_problem2.py`
- `hw1/src/run_problem3.py`

Example:

```bash
cd hw1
python src/run_problem1.py
python src/run_problem2.py
python src/run_problem3.py
```

### Homework 2

The 2026/27 implementation on this branch uses the seven-node opinion graph, the new closed random-walk network, and the cyclic open network.

Run from the repository root:

```bash
python hw2/src/run_problem1.py
python hw2/src/run_problem2.py
python hw2/src/run_problem3.py
python -m unittest discover -s hw2/tests -v
```

Problem 1 uses discrete-time French-DeGroot and Friedkin-Johnsen dynamics. Problem 2 simulates single-particle returns, 100 independent particles, and 100-particle node counts. Problem 3 simulates proportional and fixed service, including a run above the fixed-rate threshold and routing optimization. Each script is independent and writes its current results to `hw2/results/` and figures to `hw2/figures/`. The editable report is `hw2/main.tex`; after regenerating the figures, compile it from the repository root with `pdflatex hw2/main.tex` twice. The final PDF is prepared for separate submission.

### Homework 3

Main scripts:

- `hw3/src/run_problem1.py`
- `hw3/src/run_problem2.py`
- `hw3/src/run_problem3.py`
- `hw3/src/run_problem4.py`
- `hw3/src/run_games.py`

Example:

```bash
cd hw3
python src/run_problem1.py
python src/run_problem2.py
python src/run_problem3.py
python src/run_problem4.py
python src/run_games.py
```

`run_problem4.py` performs a Monte Carlo parameter search for the H1N1 model and can take longer than the other scripts.

## Outputs

Scripts may generate numerical outputs in each homework's `results/` directory and figures in each homework's `figures/` directory.

The exact output files depend on the specific script. Do not assume that every script regenerates every final report result automatically.

## Reproducibility notes

- Random seeds are used where stochastic simulations are involved.
- Monte Carlo simulations may show small numerical variability if seeds, parameters, package versions, or execution choices are changed.
- Figures and numerical results can be regenerated by running the relevant scripts.
- HW1 traffic/network exercises require the `.mat` input files to remain in `hw1/data/`, including:
  - `flow.mat`
  - `capacities.mat`
  - `traffic.mat`
  - `traveltime.mat`

