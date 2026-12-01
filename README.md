# AMOCBox

Resilience analysis of the Alkhayuon et al. three-box AMOC model under increasing
CO₂, using **Attractors 2.0.5**, Julia **1.11.7** and DynamicalSystems **3.7.0**.
[`PAPERINFO.md`](PAPERINFO.md) records the scientific methods and figure settings.

The authoritative experiment is
[`data/runs/full_v2_20261128/`](data/runs/full_v2_20261128/). It completed all
three stages in about 94 minutes and contains 146 CSV exports for 48 on-state
CO₂ levels: 289 baseline metric rows and 144 rows for the 5000-year horizon.
`data/paper/` contains the canonical copies used by the paper plotters.

> **Sampling change pending a new run.** The resilience ensembles now evaluate a
> deterministic 100×100 grid of initial conditions (see
> [Scientific coverage](#scientific-coverage)). `full_v2_20261128` and the
> `data/paper/` copies were produced by the earlier code, which drew 10,000
> uniform random initial conditions per on-state (seed `1234 + step`). Their
> values, including those quoted below, stand until a grid run has completed,
> been reviewed and been published to `data/paper/`.

## Run the complete suite

From the `AMOCBox` directory, install the environment recorded in `Manifest.toml`:

```bash
julia --project=. --startup-file=no -e 'using Pkg; Pkg.instantiate()'
```

Then run the full experiment with one command:

```bash
julia --project=. --startup-file=no scripts/run_full_suite.jl
```

The runner executes three stages in one Julia process:

1. A 52-step attractor continuation, guarded fixed-point verification, and the
   100,000-year resilience sweep on a 100×100 grid of initial conditions per on-state.
2. A 5000-year sweep using the same references and initial-condition grid.
3. The basin labels of the 100×100 resilience grid, four 3000-year trajectories
   per on-state, and all exports, followed by completeness and integrity checks.

Each invocation creates a fresh `data/runs/<run-id>/` directory. The default ID
uses a UTC timestamp and process ID; use `--run-id NAME` or `--runs-dir PATH`
to choose another location. Existing nonempty run directories are refused.
`--fresh` is accepted but is already the default; interrupted runs are not resumed.

Runs record their environment, settings, source hashes, output hashes and stage
timings in `run_manifest.toml`, with progress in `run.log`. The runner executes
a frozen source snapshot. The authoritative run records `source_git_commit`
and `source_git_path` in its manifest for recovering the exact executed source
from Git. `execution_manifest_git_path` and its SHA256 identify the unchanged
execution receipt in that commit. `diagnostics/validation.json` retains the
scientific validation, and `data/paper/provenance.json` links the canonical
copies to the run exports. A successful
`completion.json` is written only after all stages and checks pass; failures
retain their outputs and error record without a completion marker.

A new run writes to its own directory. Replacing `data/paper/` and regenerating
the paper figures are explicit publication steps after reviewing the completed
outputs. Use `Pkg.instantiate()` to reproduce the selected environment.

## Data and code

```text
AMOCBox/
├── data/
│   ├── runs/full_v2_20261128/
│   │   ├── cache/co2_continuation/                # Continuation and baseline metrics
│   │   ├── cache/co2_continuation_finite_horizon/  # 5000-year metrics
│   │   ├── exports/                              # All 146 scientific CSVs
│   │   ├── diagnostics/                          # Raw/refined references and audit
│   │   ├── run_manifest.toml
│   │   ├── run.log
│   │   └── completion.json
│   └── paper/                                   # Canonical copies consumed by plots
├── scripts/
│   ├── run_full_suite.jl
│   ├── amoc3box_co2_continuation.jl
│   ├── amoc3box_finite_horizon_resilience.jl
│   ├── amoc3box_export_paper_data.jl
│   └── plotting_paper.py
├── src/
│   ├── used_dynamical_systems.jl                  # Model and AMOC diagnostic
│   ├── co2_continuation_config.jl                # Parameter path and all search settings
│   ├── attractor_refinement.jl                   # Guarded fixed-point verification
│   ├── attractor_centered_stability.jl           # Sampling around the on-state
│   ├── resilience_sweep.jl                      # Shared metrics and sweep helpers
│   ├── experiment_io.jl                         # Run/cache/output routing
│   └── attractors_v2_compat.jl                   # Version-gated upstream API workaround
├── test/
├── plots/amocbox_paper.png                      # Also saved as PDF
├── Project.toml
└── Manifest.toml
```

The individual stage scripts are available for development; the full-suite
runner supplies their common isolated cache and export paths. The continuation
cache stores the recurrence-discovery references in `raw_attractors_cont`, the
analysis references in `attractors_cont`, `attractor_refinement_audit`,
`search_settings`, the discovery fractions in `fractions_cont`, and resilience
metrics in `nls_measures`. The discovery fractions are separate from the
on-state-centred resilience estimates on the 100×100 grid.

After recurrence discovery and matching, candidate point sets are replaced by
one equilibrium only if Newton solves agree on a stable root and trajectories
from the stored points and nearby probes converge to it. Candidates that fail
any guard retain their raw references. The current run verified 95 of 97
attractor sets, including all 48 on-states; off-state references at 784 and
798 ppm were retained after failing the strict contraction guard. The
`search=fp1-...` cache signature hashes the recurrence and refinement settings;
change the signature's algorithm version when changing the algorithm.

## Scientific coverage

The parameter path interpolates between 280 and 560 ppm calibrations and
extrapolates to 952 ppm. Its 49 regularly spaced points are supplemented by
903, 905.8 and 906.64 ppm. The on-state persists at 48 sampled levels from
280 through 906.64 ppm; all five resilience measures are available throughout
that range. At 910 ppm only the reversed off-state is found. Its additional
AMOC-strength row is labelled `off` and excluded from the plotted on-state curve.

The resilience ensemble evaluates a regular 100×100 grid of 10,000 initial
conditions spanning the ±2 g/kg square centred on each verified on-state, edges
included, with a spacing of 4/99 ≈ 0.04 g/kg per axis. No random numbers are
drawn. Convergence means entry within 0.05 g/kg of an attractor. The 5000-year
sweep uses the same grid and references with a shorter cutoff.

In the random-sample run `full_v2_20261128`, all samples in the 100,000-year
sweep were assigned to an attractor and the longest observed convergence time
was 69,235 years. The table below is from that run.

| CO₂ (ppm) | Characteristic return time (yr) | Mean on-state convergence time, 100,000-year horizon (yr) | On-state basin fraction, 5000-year horizon |
| --- | ---: | ---: | ---: |
| 905.8 | 6,372 | 17,497 | 0.0081 |
| 906.64 | 9,799 | 25,730 | 0.0049 |

Local resilience is the reciprocal of the characteristic return time. Mean
convergence time is conditional on return to the on-state. Basin fractions and
minimal critical shocks refer to the sampled square and the stated horizon; the
minimal critical shock is resolved only to the grid spacing.

## Paper figures

To render the AMOCBox figure from `data/paper/`:

```bash
python scripts/plotting_paper.py
```

It shows 280 and 448 ppm, with the first 2000 years of the stored 3000-year
trajectories above the salinity phase portraits. Initial offsets are
`(−1.6,+1.6)`, `(+1.6,+1.6)`, `(−1.6,−1.6)` and `(+1.6,−1.8)` g/kg. Phase
portraits show the full trajectories over the 100×100 resilience grid, classified
with the same 0.05 g/kg threshold and 100,000-year cutoff as the resilience
measures; the plotted neighbourhood circles have the same 0.05 g/kg radius.
Salinity axes use `35 + 10*S_internal` g/kg.

The script writes `plots/amocbox_paper.png` and `.pdf`, then copies the PNG to
`../paper/figures/amocbox_paper.png`. Set `AMOC_PAPER_DIR` for a separate paper
checkout. To inspect another run without publication, supply `--data-dir`,
`--output-dir` and `--no-publish`.

The cross-model `../synthesis_figure.py` reads both canonical metric CSVs and
the attractor CSVs. Its displayed Box curves end at 903 ppm for AMOC strength
and local resilience, 826 ppm for salinity gradient, 882 ppm for mean convergence
time, and 906.64 ppm for basin volume and minimal critical shock. These display
cutoffs do not limit the exported metrics. Dashed curves use the 5000-year
horizon; basin fraction is multiplied by the sampled area, 16 (g/kg)².

Python plotting requires `numpy`, `matplotlib` and `pandas`, plus the shared
`../amoc_plot_style.py` and `../paper_figures.py` helpers.
