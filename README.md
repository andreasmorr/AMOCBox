# AMOCBox

Resilience analysis of the Alkhayuon et al. 3-box AMOC model under increasing CO₂, using [Attractors.jl](https://juliadynamics.github.io/DynamicalSystemsDocs.jl/attractors/stable/).

The paper-facing experiment setup is summarized in `PAPERINFO.md`; this README
is kept as an operational guide for running and navigating the submodule.

The default Julia environment uses **Attractors 2.0.5**. Existing paper results
retain their **Attractors 1.36.0** provenance; upgrading the code does not
regenerate them. The preserved environment and source revision are described in
[`environments/paper-v1/README.md`](environments/paper-v1/README.md).

The model is parametrised for 1×CO₂ (280 ppm, pre-industrial) and 2×CO₂ (560 ppm) settings. The parameter curve is extrapolated beyond 2×CO₂ up to t=2.4 (952 ppm) in steps of Δt=0.05 (14 ppm), with three extra refinement points at t=2.225 (903 ppm), t=2.235 (905.8 ppm) and t=2.238 (906.64 ppm) between the last regular on-state step (896 ppm) and 910 ppm. This gives 52 continuation points. The current canonical paper dataset reports stability and resilience measures while the AMOC-on attractor is present, i.e. for 48 CO₂ levels from 280 ppm through 906.64 ppm (characteristic return time and local resilience are absent at 905.8 and 906.64 ppm and end at 903 ppm). The on-state fixed point loses stability in a Hopf bifurcation at t ≈ 2.2435 (≈ 908.2 ppm). The `amoc_strength_sv` rows in `resilience_vs_co2_boxmodel.csv` contain one further point at 910 ppm: there the on-state is no longer found and the value (≈ −7.6 Sv) is that of the remaining off-state, explicitly labelled `attractor = off` and excluded from the paper's on-state curve. The export script produces one set of basin, trajectory, and attractor CSVs for each step where the on-attractor is present, tagged by the rounded CO₂ value (e.g. `280ppm`, `294ppm`, …, `896ppm`, `903ppm`, `906ppm`, `907ppm`). The paper figure compares two scenarios: 280 ppm (pre-industrial, t=0) and 448 ppm (t=0.6).

The saved paper on-state references at 905.8 and 906.64 ppm contain multiple points.
The completed v2 suite uses verified fixed points and produces different
resilience estimates near the Hopf bifurcation; see the comparison below and
`PAPERINFO.md`. The canonical paper dataset has not been replaced.

---

## File structure

```
AMOCBox/
├── scripts/
│   ├── run_full_suite.jl              # One-command fresh run with provenance and completion checks
│   ├── amoc3box_co2_continuation.jl   # Global continuation along CO₂ parameter curve
│   ├── amoc3box_finite_horizon_resilience.jl # Same resilience sweep with a 5000-yr cutoff
│   ├── amoc3box_export_paper_data.jl  # Export CSVs for paper figures
│   └── plotting_paper.py              # Paper figure (reads exported CSVs)
├── src/
│   ├── used_dynamical_systems.jl      # Box model definitions and CO₂-continuation constructor
│   ├── co2_continuation_config.jl     # Shared t grid, sample sizes and cache configuration
│   ├── experiment_io.jl              # Versioned caches and separate candidate exports
│   ├── attractors_v2_compat.jl        # Narrow workaround for upstream continuation typo
│   ├── attractor_refinement.jl       # Verify stable equilibria before using single-point references
│   ├── resilience_sweep.jl            # Shared sweep settings and continuation helpers
│   └── attractor_centered_stability.jl # Custom stability measures with per-step centred sampling
├── data/
│   ├── runs/<run-id>/                 # Isolated full-suite caches, exports, diagnostics and source snapshot
│   ├── co2_continuation/              # Cached results from CO₂ continuation runs (.jld2)
│   ├── co2_continuation_finite_horizon/ # Cached finite-cutoff resilience sweeps (.jld2)
│   ├── exports/                       # New exports, separated by environment
│   │   └── attractors-2.0.5/          # Default v2 output (after a new run)
│   └── paper/                         # Preserved v1 CSVs used by paper plots
│       ├── basin_{co2}ppm.csv              # 60×60 basin label grid (one per t step)
│       ├── trajectories_{co2}ppm.csv       # Perturbed IC trajectories (one per t step)
│       ├── attractors_{co2}ppm.csv         # Attractor positions in salinity space (one per t step)
│       ├── resilience_vs_co2_boxmodel.csv  # Resilience measures vs CO₂ (100 000-yr cutoff)
│       └── resilience_vs_co2_boxmodel_T5000.csv # Cutoff-dependent measures, 5000-yr cutoff
├── plots/
│   └── amocbox_paper.png              # Output paper figure (300 dpi PNG)
├── environments/
│   └── paper-v1/                     # Preserved original Project/Manifest
├── Project.toml
└── Manifest.toml                     # Default Attractors 2.0.5 environment
```

---

## Scripts

### `amoc3box_co2_continuation.jl`

Runs global attractor continuation along `params(t) = params_1x + t * (params_2x - params_1x)`, where `t=0` is pre-industrial (280 ppm) and `t=1` is 2×CO₂ (560 ppm). The curve is extrapolated to `t=2.4` (952 ppm); the t grid (Δt=0.05 plus the refinement points `t=2.225`, 903 ppm, `t=2.235`, 905.8 ppm, and `t=2.238`, 906.64 ppm) and the sample sizes are defined in `src/co2_continuation_config.jl`, which is shared with the export script. Stability and resilience measures are computed along the curve while the on-attractor is present and saved via DrWatson's `produce_or_load`. Also exports `data/exports/attractors-2.0.5/resilience_vs_co2_boxmodel.csv` by default with AMOC strength (Sv) and the four resilience metrics used in the synthesis figure.

**Attractor-centred sampling**: the resilience measures use a custom function (`src/attractor_centered_stability.jl`) rather than `Attractors.stability_quantifiers_along_continuation`. At each continuation step the centroid of the AMOC-on attractor is computed, and initial conditions for the stability measures are drawn uniformly from a ±2 g/kg box around that centroid (±0.2 in model units, where 1 model unit = 10 g/kg). This ensures the perturbation experiment is always physically anchored to the current on-state position as it drifts with CO₂, rather than sampling from a fixed global grid.

**Resilience measures exported to CSV**: `characteristic_return_time`, `local_resilience` (= 1/`characteristic_return_time`, the primary local-resilience metric for the synthesis figure), `mean_convergence_time` (mean over the initial conditions that converge to the on-state; the Attractors.jl value, which is averaged over all samples, is divided by `basin_stability`), `basin_stability`, `minimal_critical_shock_magnitude`.

### `amoc3box_finite_horizon_resilience.jl`

Repeats the resilience sweep with a finite convergence cutoff (default `FINITE_HORIZON_YEARS = 5000`, the analysis horizon of the Boussinesq and CLIMBER-X experiments; another value can be passed as the first argument). It loads the attractors from the continuation cache and uses the same seeded initial conditions and settings (`resilience_sweep` in `src/resilience_sweep.jl`), so only the cutoff differs: an initial condition counts as converged only if it enters an ε-neighbourhood within the cutoff, and is otherwise labelled unassigned (-1). Writes `data/exports/attractors-2.0.5/resilience_vs_co2_boxmodel_T5000.csv` by default with `basin_stability`, `mean_convergence_time` and `minimal_critical_shock_magnitude`. The synthesis figure currently reads the preserved v1 comparison; new exports are used only after validation and deliberate promotion to `data/paper/`.

### `amoc3box_export_paper_data.jl`

Loads the JLD2 continuation cache and exports one set of CSVs per retained t step to `data/exports/attractors-2.0.5/` by default, skipping steps where the on-attractor is absent. For each exported step (tagged `{co2}ppm`; 280 ppm through 907 ppm, i.e. 906.64 ppm) it:
- uses `BasinMapProximity` with the pre-found continuation attractors (fast, no fresh attractor search),
- computes a 60×60 basin grid centred on the on-attractor (±0.2 model units = ±2 g/kg),
- integrates four trajectories for 3000 model years from offsets
  `(−1.6,+1.6)`, `(+1.6,+1.6)`, `(−1.6,−1.6)` and `(+1.6,−1.8)` g/kg
  relative to the on-attractor centre,
- writes `basin_{co2}ppm.csv`, `trajectories_{co2}ppm.csv`, and `attractors_{co2}ppm.csv`.

Must be run after `amoc3box_co2_continuation.jl` has produced the JLD2 cache.

### Automatic fixed-point verification

After raw recurrence discovery and matching, `src/attractor_refinement.jl`
checks small candidate point sets. It replaces a set by one equilibrium only
when Newton solves from every stored point and the centroid agree on a stable
root, preserve the AMOC branch, and further trajectories from the original
points and nearby probes converge to it. Cycles and candidates that fail any
check retain their raw references. No single-point representation is forced.

The cache retains `raw_attractors_cont`, the references used for analysis in
`attractors_cont`, `attractor_refinement_audit`, and `search_settings`. Both
horizon sweeps and the basin/trajectory exporter use the same refined references.
The settings in `src/co2_continuation_config.jl` produce a compact
`search=fp1-...` cache signature, preventing reuse of an unrefined v2 cache.
Changing the refinement algorithm requires a signature-version bump. Existing
paper caches remain load-only and retain their original references.

### `src/co2_continuation_config.jl`

Single definition of the continuation grid (`T_START`, `T_END`, `T_STEP`, `T_REFINE`), the sample sizes, the random seed (`SEED`; the global-continuation sampler uses `SEED`, the resilience sampler at step `i` uses `SEED + i`, so runs are reproducible), and the `produce_or_load` configuration used by both Julia scripts. Every entry of the configuration appears in the JLD2 cache file name, so changing any of them (including adding refinement points) triggers a fresh continuation run instead of silently loading an old cache.

### `src/used_dynamical_systems.jl`

Box model definitions for the 1×CO₂ and 2×CO₂ parameter sets, the generic `amoc3box_at_t(t)` continuation constructor, and the `amoc_strength` diagnostic (returns overturning in m³/s; divide by 1×10⁶ for Sv).

---

## Paper figure

`plotting_paper.py` produces a publication-quality 4-panel figure using the shared design language from `../amoc_plot_style.py`.

**Figure layout:**
- **Top row** (shorter): AMOC strength over the first 2000 model years of the stored 3000-year trajectories at 280 ppm (pre-industrial, left) and 448 ppm (right). AMOC-on and AMOC-off equilibria shown as dashed horizontal lines.
- **Bottom row** (square): 2D salinity phase portrait (N. Atlantic vs Tropical Atlantic box salinity). Basin of attraction shown as pale background colour. Trajectories are plotted at fixed opacity; IC starting points marked with a circle. Attractor neighbourhoods shown as circles (0.05 g/kg radius in model units). Axes are labelled in g/kg: the model's internal salinity variable has offset 35 g/kg (i.e. a model value of 0 corresponds to 35 g/kg) and a scale of 10 g/kg per unit (i.e. a step of 0.1 in model units equals 1 g/kg).

Output: `plots/amocbox_paper.png` (300 dpi PNG). The script also copies the
same image to `../paper/figures/amocbox_paper.png`, so the paper repository is
ready to compile independently in Overleaf. Set `AMOC_PAPER_DIR` to the paper
repository directory when it is checked out elsewhere.

---

## Usage

From the `AMOCBox` project root, run the complete scientific suite with:

```bash
julia --project=. --startup-file=no scripts/run_full_suite.jl
```

The runner freezes the source and environment, then runs these stages in one
Julia process:

1. The full 52-step attractor search, guarded fixed-point verification, and
   100,000-year resilience sweep with 10,000 initial conditions at each on-state.
2. The 5000-year resilience sweep using the same references and seeded samples.
3. The 60×60 basin grids, four 3000-year trajectories per on-state, and all CSV
   exports, followed by completeness and integrity checks.

Each invocation starts fresh in `data/runs/<run-id>/`. The default ID uses the
UTC timestamp and process ID; set `--run-id NAME` to choose one, or
`--runs-dir PATH` to place runs elsewhere. Existing nonempty run directories are
refused. `--fresh` is accepted but is already the default; interrupted runs are
not resumed.

The run contains `cache/`, `exports/`, `diagnostics/`, a frozen `source/` tree,
`run.log`, and `run_manifest.toml` with versions, settings, hashes and stage
timings. `completion.json` is written only after all stages and export checks
succeed. Inspect and compare candidate results only after that marker exists.
A failed run records its error and has no completion marker. The paper continues
to use `data/paper/`; adoption and figure refresh follow the completed comparison.

The complete Attractors 2.0.5 suite
[`full_v2_20261128`](data/runs/full_v2_20261128/) finished all three stages in
about 94 minutes, with 146 CSV exports covering 48 on-state levels (289 baseline
metric rows and 144 finite-horizon rows). Characteristic return time and local
resilience are now available at 905.8 and 906.64 ppm in this candidate dataset.
At these levels, the 100,000-year mean convergence times changed from about
15,085 to 17,497 years and from 20,760 to 25,730 years, respectively; the
5000-year basin fractions changed from 0.0194 to 0.0081 and from 0.0125 to 0.0049.
See the [comparison report](data/runs/full_v2_20261128/comparison/comparison.json).
Because results differ, the previous results, environment and legacy test
fixtures are retained. `data/paper/` still contains the previous dataset,
pending review and adoption of the candidate results.

The individual stage scripts remain available for development. Outside the
full-suite runner they use `data/co2_continuation/attractors-2.0.5/` and
`data/co2_continuation_finite_horizon/attractors-2.0.5/` for caches, and
`data/exports/attractors-2.0.5/` for CSV exports. The original caches and
`data/paper/` exports are retained. New candidate exports require comparison
and deliberate adoption before they replace paper data. The analysis scripts
produce data only, and
`plotting_paper.py` writes the paper figure to both `plots/` and the paper
repository. Historical diagnostic plots and superseded continuation caches
are not part of the active workflow.

For inspection of existing metric caches only, `AMOCBOX_CACHE_SOURCE=paper-v1`
loads the legacy caches and writes to `data/exports/paper-v1/`; it does not run
missing legacy experiments. The basin/trajectory exporter rejects this mode
under v2 because it performs fresh integrations. Exact historical reproduction
requires the preserved v1 environment together with the original source revision.

The migration keeps the convergence cutoff, sampling seeds and conditional-mean
normalization. It also includes a version-gated workaround for three undefined
`sampler` references in Attractors 2.0.5's continuation function; see
`src/attractors_v2_compat.jl`. The original scientific results retain their
v1 provenance and the near-Hopf qualification above. The completed v2 suite
contains the new continuation, both horizon sweeps and the relevant exports;
comparison and adoption remain separate from computation.

Before enabling fixed-point refinement, validation on 2026-11-28 passed all
83 Julia migration tests. Comparisons with
v1 at 280, 448, 896, 903, 905.8 and 906.64 ppm used 64 initial conditions per
level and both horizons: all 384 initial-condition rows and 603 metric entries
matched exactly. A separate short continuation and a reduced workflow through
all three production scripts also passed. Existing production data/cache hashes
and the preserved legacy environment are unchanged. These checks establish
migration compatibility for the tested cases; they do not establish equality
after reference refinement, constitute a full production rerun, or validate the
legacy near-Hopf reference sets.

Refinement validation on 2026-11-28 passed all 152 tests (83 migration and 69
refinement). A fresh 52-step continuation with 100 initial conditions per step
reproduced the original raw references exactly. The guard verified 95 of 97
references, including all 48 on-states; the two- and four-point on-state sets at
905.8 and 906.64 ppm became verified singletons. Rejected references and tested
cycles were preserved. The reduced three-script workflow also passed. These
validation checks preceded the full suite described above and left the original
production data unchanged. The refined references have not yet been adopted
into the canonical paper results.

---

## Dependencies

Julia dependencies are listed in `Project.toml`, including [DrWatson](https://juliadynamics.github.io/DrWatson.jl/stable/), [DynamicalSystems.jl](https://juliadynamics.github.io/DynamicalSystemsDocs.jl/dynamicalsystems/stable/), [Attractors.jl](https://juliadynamics.github.io/DynamicalSystemsDocs.jl/attractors/stable/), and `CSV`. The default `Manifest.toml` fixes Julia **1.11.7**, Attractors **2.0.5**, and DynamicalSystems **3.7.0**, together with their exact dependency versions. The preserved paper environment in `environments/paper-v1/` fixes Julia **1.11.7**, Attractors **1.36.0**, and DynamicalSystems **3.6.7**.

To reproduce this environment, use Julia 1.11.7 and instantiate the project
from the `AMOCBox` directory:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Use `Pkg.instantiate()` to install the selected manifest without updating it.
The current source uses the v2 API. For original paper reproduction, follow
[the v1 instructions](environments/paper-v1/README.md), including the original
source checkout.
Python requires `numpy`, `matplotlib`, and `pandas`, plus the shared
`amoc_plot_style.py` and `paper_figures.py` helpers in the parent repository.
