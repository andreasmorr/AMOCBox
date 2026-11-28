# AMOCBox

Resilience analysis of the Alkhayuon et al. 3-box AMOC model under increasing CO₂, using [Attractors.jl](https://juliadynamics.github.io/DynamicalSystemsDocs.jl/attractors/stable/).

The paper-facing experiment setup is summarized in `PAPERINFO.md`; this README
is kept as an operational guide for running and navigating the submodule.

The model is parametrised for 1×CO₂ (280 ppm, pre-industrial) and 2×CO₂ (560 ppm) settings. The parameter curve is extrapolated beyond 2×CO₂ up to t=2.4 (952 ppm) in steps of Δt=0.05 (14 ppm), with three extra refinement points at t=2.225 (903 ppm), t=2.235 (905.8 ppm) and t=2.238 (906.64 ppm) between the last regular on-state step (896 ppm) and 910 ppm. This gives 52 continuation points. Stability and resilience measures are reported while the AMOC-on attractor is present, i.e. for 48 CO₂ levels from 280 ppm through 906.64 ppm (characteristic return time / local resilience was NaN at 905.8 and 906.64 ppm and ends at 903 ppm). The on-state fixed point loses stability in a Hopf bifurcation at t ≈ 2.2435 (≈ 908.2 ppm). The `amoc_strength_sv` rows in `resilience_vs_co2_boxmodel.csv` contain one further point at 910 ppm: there the on-state is no longer found and the value (≈ −7.6 Sv) is that of the remaining off-state, even though the row is labelled `attractor = on`. The export script produces one set of basin, trajectory, and attractor CSVs for each step where the on-attractor is present, tagged by the rounded CO₂ value (e.g. `280ppm`, `294ppm`, …, `896ppm`, `903ppm`, `906ppm`, `907ppm`). The paper figure compares two scenarios: 280 ppm (pre-industrial, t=0) and 448 ppm (t=0.6).

---

## File structure

```
AMOCBox/
├── scripts/
│   ├── amoc3box_co2_continuation.jl   # Global continuation along CO₂ parameter curve
│   ├── amoc3box_finite_horizon_resilience.jl # Same resilience sweep with a 5000-yr cutoff
│   ├── amoc3box_export_paper_data.jl  # Export CSVs for paper figures
│   └── plotting_paper.py              # Paper figure (reads exported CSVs)
├── src/
│   ├── used_dynamical_systems.jl      # Box model definitions and CO₂-continuation constructor
│   ├── co2_continuation_config.jl     # Shared t grid, sample sizes and cache configuration
│   ├── resilience_sweep.jl            # Shared sweep settings and continuation helpers
│   └── attractor_centered_stability.jl # Custom stability measures with per-step centred sampling
├── data/
│   ├── co2_continuation/              # Cached results from CO₂ continuation runs (.jld2)
│   ├── co2_continuation_finite_horizon/ # Cached finite-cutoff resilience sweeps (.jld2)
│   └── paper/                         # CSV exports for plotting
│       ├── basin_{co2}ppm.csv              # 60×60 basin label grid (one per t step)
│       ├── trajectories_{co2}ppm.csv       # Perturbed IC trajectories (one per t step)
│       ├── attractors_{co2}ppm.csv         # Attractor positions in salinity space (one per t step)
│       ├── resilience_vs_co2_boxmodel.csv  # Resilience measures vs CO₂ (100 000-yr cutoff)
│       └── resilience_vs_co2_boxmodel_T5000.csv # Cutoff-dependent measures, 5000-yr cutoff
├── plots/
│   └── amocbox_paper.png              # Output paper figure (300 dpi PNG)
└── Project.toml
```

---

## Scripts

### `amoc3box_co2_continuation.jl`

Runs global attractor continuation along `params(t) = params_1x + t * (params_2x - params_1x)`, where `t=0` is pre-industrial (280 ppm) and `t=1` is 2×CO₂ (560 ppm). The curve is extrapolated to `t=2.4` (952 ppm); the t grid (Δt=0.05 plus the refinement points `t=2.225`, 903 ppm, `t=2.235`, 905.8 ppm, and `t=2.238`, 906.64 ppm) and the sample sizes are defined in `src/co2_continuation_config.jl`, which is shared with the export script. Stability and resilience measures are computed along the curve while the on-attractor is present and saved via DrWatson's `produce_or_load`. Also directly exports `data/paper/resilience_vs_co2_boxmodel.csv` with AMOC strength (Sv) and the four resilience metrics used in the synthesis figure.

**Attractor-centred sampling**: the resilience measures use a custom function (`src/attractor_centered_stability.jl`) rather than `Attractors.stability_measures_along_continuation`. At each continuation step the centroid of the AMOC-on attractor is computed, and initial conditions for the stability measures are drawn uniformly from a ±2 psu box around that centroid (±0.2 in model units, where 1 model unit = 10 psu). This ensures the perturbation experiment is always physically anchored to the current on-state position as it drifts with CO₂, rather than sampling from a fixed global grid.

**Resilience measures exported to CSV**: `characteristic_return_time`, `local_resilience` (= 1/`characteristic_return_time`, the primary local-resilience metric for the synthesis figure), `mean_convergence_time` (mean over the initial conditions that converge to the on-state; the Attractors.jl value, which is averaged over all samples, is divided by `basin_stability`), `basin_stability`, `minimal_critical_shock_magnitude`.

### `amoc3box_finite_horizon_resilience.jl`

Repeats the resilience sweep with a finite convergence cutoff (default `FINITE_HORIZON_YEARS = 5000`, the analysis horizon of the Boussinesq and CLIMBER-X experiments; another value can be passed as the first argument). It loads the attractors from the continuation cache and uses the same seeded initial conditions and settings (`resilience_sweep` in `src/resilience_sweep.jl`), so only the cutoff differs: an initial condition counts as converged only if it enters an ε-neighbourhood within the cutoff, and is otherwise labelled unassigned (-1). Writes `data/paper/resilience_vs_co2_boxmodel_T5000.csv` with `basin_stability`, `mean_convergence_time` and `minimal_critical_shock_magnitude`, shown as dashed 3-box lines in the synthesis figure.

### `amoc3box_export_paper_data.jl`

Loads the JLD2 continuation cache and exports one set of CSVs per retained t step to `data/paper/`, skipping steps where the on-attractor is absent. For each exported step (tagged `{co2}ppm`; 280 ppm through 907 ppm, i.e. 906.64 ppm) it:
- uses `AttractorsViaProximity` with the pre-found continuation attractors (fast, no fresh attractor search),
- computes a 60×60 basin grid centred on the on-attractor (±0.2 model units = ±2 psu),
- integrates four trajectories from the grid corners (±0.8×0.2 model units),
- writes `basin_{co2}ppm.csv`, `trajectories_{co2}ppm.csv`, and `attractors_{co2}ppm.csv`.

Must be run after `amoc3box_co2_continuation.jl` has produced the JLD2 cache.

### `src/co2_continuation_config.jl`

Single definition of the continuation grid (`T_START`, `T_END`, `T_STEP`, `T_REFINE`), the sample sizes, the random seed (`SEED`; the global-continuation sampler uses `SEED`, the resilience sampler at step `i` uses `SEED + i`, so runs are reproducible), and the `produce_or_load` configuration used by both Julia scripts. Every entry of the configuration appears in the JLD2 cache file name, so changing any of them (including adding refinement points) triggers a fresh continuation run instead of silently loading an old cache.

### `src/used_dynamical_systems.jl`

Box model definitions for the 1×CO₂ and 2×CO₂ parameter sets, the generic `amoc3box_at_t(t)` continuation constructor, and the `amoc_strength` diagnostic (returns overturning in m³/s; divide by 1×10⁶ for Sv).

---

## Paper figure

`plotting_paper.py` produces a publication-quality 4-panel figure using the shared design language from `../amoc_plot_style.py`.

**Figure layout:**
- **Top row** (shorter): AMOC strength vs time for 4 selected trajectories at 280 ppm (pre-industrial, left) and 448 ppm (right). AMOC-on and AMOC-off equilibria shown as dashed horizontal lines.
- **Bottom row** (square): 2D salinity phase portrait (N. Atlantic vs Tropical Atlantic box salinity). Basin of attraction shown as pale background colour. Trajectories are plotted at fixed opacity; IC starting points marked with a circle. Attractor neighbourhoods shown as circles (0.05 psu radius in model units). Axes are labelled in psu: the model's internal salinity variable has offset 35 psu (i.e. a model value of 0 corresponds to 35 psu) and a scale of 10 psu per unit (i.e. a step of 0.1 in model units equals 1 psu).

Output: `plots/amocbox_paper.png` (300 dpi PNG). The script also copies the
same image to `../paper/figures/amocbox_paper.png`, so the paper repository is
ready to compile independently in Overleaf. Set `AMOC_PAPER_DIR` to the paper
repository directory when it is checked out elsewhere.

---

## Usage

From the project root:

```bash
# 1. Run continuation analysis (also exports resilience_vs_co2_boxmodel.csv)
julia --project scripts/amoc3box_co2_continuation.jl

# 2. Repeat the resilience sweep with a 5000-year convergence cutoff
julia --project scripts/amoc3box_finite_horizon_resilience.jl

# 3. Export paper data (basin grids, trajectories, attractors for all t steps)
julia --project scripts/amoc3box_export_paper_data.jl

# 4. Generate paper figure
python scripts/plotting_paper.py
```

Results are cached in `data/`; the current continuation cache and all paper
data exports are retained. The analysis scripts produce data only, and
`plotting_paper.py` writes the paper figure to both `plots/` and the paper
repository. Historical diagnostic plots and superseded continuation caches
are not part of the active workflow.

---

## Dependencies

Julia dependencies are listed in `Project.toml`, including [DrWatson](https://juliadynamics.github.io/DrWatson.jl/stable/), [DynamicalSystems.jl](https://juliadynamics.github.io/DynamicalSystemsDocs.jl/dynamicalsystems/stable/), [Attractors.jl](https://juliadynamics.github.io/DynamicalSystemsDocs.jl/attractors/stable/), and `CSV`. Python requires `numpy`, `matplotlib`, and `pandas`, plus the shared `amoc_plot_style.py` and `paper_figures.py` helpers in the parent repository. Install Julia packages with:

```julia
using Pkg; Pkg.instantiate()
```
