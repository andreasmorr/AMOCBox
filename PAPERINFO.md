# PAPERINFO: AMOCBox

## Scope and authoritative results

This file records the implemented AMOCBox experiment for the manuscript methods,
results and figures. The reduced Wood/Alkhayuon three-box model is represented
by a two-dimensional ODE in North Atlantic and Tropical Atlantic salinity
anomalies.

The paper uses **Attractors 2.0.5**, Julia **1.11.7** and DynamicalSystems
**3.7.0**, fixed by `Project.toml` and `Manifest.toml`. The authoritative run is
[`data/runs/full_v2_20261128/`](data/runs/full_v2_20261128/). Its three stages
completed in about 94 minutes and passed the export checks: 146 CSV files,
48 on-state CO2 levels, 289 baseline metric rows and 144 finite-horizon rows.

**Sampling change pending a new run.** The code now evaluates the resilience
measures on a deterministic 100×100 grid of initial conditions (see
"Resilience sampling and horizons"). `full_v2_20261128` and the `data/paper/`
copies were produced by the earlier code, which drew 10,000 uniform random initial
conditions per on-state with seed `1234 + step`. All ensemble-dependent values
quoted in this file (basin fractions, convergence times, minimal critical shocks,
the 69,235-year maximum and the display cutoffs) are from that run and must be
refreshed once a grid run has completed, been reviewed and been published. Local
measures and attractor positions do not depend on the sampling.

The run's `cache/`, `exports/` and `diagnostics/` contain the scientific results.
`run_manifest.toml` records settings, versions, hashes and timings;
`completion.json` confirms successful completion. The manifest's
`source_git_commit` and `source_git_path` identify the exact executed code in
Git; `execution_manifest_git_path` and its SHA256 identify the unchanged
execution receipt there. `diagnostics/validation.json` records scientific
validation, and `data/paper/provenance.json` identifies the adopted exports.
`data/paper/` contains
canonical copies of the exports consumed by `scripts/plotting_paper.py` and
`../synthesis_figure.py`:

- `resilience_vs_co2_boxmodel.csv`: the 100,000-year horizon;
- `resilience_vs_co2_boxmodel_T5000.csv`: the 5000-year horizon;
- `attractors_{co2}ppm.csv`, `basin_{co2}ppm.csv` and
  `trajectories_{co2}ppm.csv`: one set for each of the 48 on-state levels.

The complete fresh workflow is
`julia --project=. --startup-file=no scripts/run_full_suite.jl` from the
AMOCBox directory after `Pkg.instantiate()`. It runs continuation and fixed-point
verification, both resilience sweeps, and all basin/trajectory exports in one
Julia process. Each run has an isolated directory and a frozen source snapshot;
a nonempty run directory cannot be reused. A completion marker is written only
after all three stages and integrity checks pass. See `README.md` for operational
options and figure commands.

## Model State And Units

The dynamical state is two-dimensional:

- `S_N`: North Atlantic salinity anomaly.
- `S_T`: Tropical Atlantic salinity anomaly.

Internal state units are `100 * (S - S_0)`, with `S_0 = 0.035` in the parameter
file convention. For paper plots, internal salinity `x` is displayed as
`35 + 10*x` g/kg. Therefore:

- `1.0` internal salinity unit equals `10 g/kg`.
- `0.1` internal salinity units equals `1 g/kg`.
- `0.2` internal salinity units equals `2 g/kg`.
- `0.005` internal salinity units equals `0.05 g/kg`.

The model also contains prescribed or diagnostic salinities for other boxes:

- Southern-box salinity `S_S` is prescribed by the parameter vector.
- Deep-box salinity `S_B` is prescribed by the parameter vector.
- Indo-Pacific salinity `S_IP` is diagnostically determined by salt conservation.

Do not describe the implemented AMOCBox reduction as one where the Southern
Ocean salinity is the diagnostic salt-conservation variable. In this code, the
diagnostic salinity is `S_IP`.

The AMOC strength diagnostic `q` is returned in cubic meters per second and is
converted to Sverdrups by dividing by `1e6`.

## Model Equations As Implemented

The ODE state is `S = (S_N, S_T)`. The freshwater hosing parameter `H` is present
in the model code but is set to `0.0` in both the 1xCO2 and 2xCO2 parameter
vectors used for the CO2 continuation.

Before evaluating the right-hand side, the hosing-adjusted fluxes are

```text
F_N <- F_N + 0.1311e6 * H
F_T <- F_T + 0.6961e6 * H
```

With `H = 0`, these reduce to the prescribed freshwater fluxes.

The prescribed dimensional salinities `S_S` and `S_B` are converted into the
internal anomaly convention:

```text
S_S <- 100 * (S_S - S_0)
S_B <- 100 * (S_B - S_0)
```

Indo-Pacific salinity is diagnosed from total salt content:

```text
S_IP = 100 * (
    C
    - (V_N*S_N + V_T*S_T + V_S*S_S + V_B*S_B) / 100
    - S_0 * (V_N + V_T + V_S + V_IP + V_B)
) / V_IP
```

The overturning strength is

```text
q = lambda * (alpha*(T_S - T_0) + beta*(S_N - S_S)/100)
    / (1 + lambda*alpha*mu)
```

The flow direction switches at `q = 0`.

For `q >= 0`:

```text
dS_N/dt = Y/V_N * (
    q*(S_T - S_N)/100
    + K_N*(S_T - S_N)/100
    - F_N*S_0
)

dS_T/dt = Y/V_T * (
    q*(gamma*S_S + (1 - gamma)*S_IP - S_T)/100
    + K_S*(S_S - S_T)/100
    + K_N*(S_N - S_T)/100
    - F_T*S_0
)
```

For `q < 0`:

```text
dS_N/dt = Y/V_N * (
    -q*(S_B - S_N)/100
    + K_N*(S_T - S_N)/100
    - F_N*S_0
)

dS_T/dt = Y/V_T * (
    -q*(S_N - S_T)/100
    + K_S*(S_S - S_T)/100
    + K_N*(S_N - S_T)/100
    - F_T*S_0
)
```

## CO2 forcing coordinate

The full parameter vector follows the straight path

```text
params(t) = params_1x + t * (params_2x - params_1x)
CO2(t) = 280 ppm + 280 ppm * t
```

The labels interpolate between the 1xCO2 and 2xCO2 calibrations; `t > 1` is an
extrapolation, not an additional physical calibration. The continuation has
52 points: `t = 0:0.05:2.4` (49 points, 14 ppm spacing), plus
`t = 2.225, 2.235, 2.238` (903, 905.8 and 906.64 ppm). The last regular point
with an on-state is 896 ppm. The on-state loses stability in a Hopf bifurcation
near `t = 2.2435`, approximately 908.2 ppm. At the next sampled step, 910 ppm,
only the reversed off-state is found.

All resilience measures, including characteristic return time and local
resilience, are available for 48 on-state levels from 280 through 906.64 ppm.
The baseline CSV has one additional AMOC-strength value at 910 ppm, explicitly
labelled `attractor = off` and excluded from the plotted on-state curve.
Per-level CSV filenames round the CO2 label: 905.8 and 906.64 ppm use
`906ppm` and `907ppm`, respectively. The complete metric range ends at
906.64 ppm; the broader continuation range does not imply metrics through
952 ppm or a universal convergence-time limit beyond the last on-state sample.

## CO2-Varying Parameters

The continuation linearly interpolates/extrapolates all parameters whose 1xCO2
and 2xCO2 values differ.

Changing parameters include:

- box volumes `V_N`, `V_T`, `V_S`, `V_IP`, `V_B`,
- freshwater fluxes `F_N`, `F_T`,
- temperatures `T_S`, `T_0`,
- mixing coefficients `K_N`, `K_S`,
- hydraulic constant `lambda`,
- mixing fraction `gamma`,
- momentum-advection coefficient `mu`,
- total salinity content `C`.

Parameters that are unchanged between the 1xCO2 and 2xCO2 vectors include:

- hosing `H = 0.0`,
- prescribed salinities `S_S`, initial `S_IP` placeholder, and `S_B`,
- expansion/contraction coefficients `alpha`, `beta`,
- reference salinity `S_0`,
- time-scaling parameter `Y`.

## Numerical solver and attractor search

The model uses `CoupledODEs(amoc_rule, u0, params)` with `Rosenbrock23()`, absolute
and relative tolerances `1e-7`, and initial state `SVector(0.0, 0.4)`.
`BasinMapRecurrences` and `AttractorSeedContinueMatch` discover and match
attractors along the full parameter path, using 100 initial conditions per step.
The AMOC-on ID is selected by maximum AMOC strength at the first nonempty step
and tracked thereafter.

The fixed recurrence-search grid spans `S_N in [-1, 1]` with 101 points and
`S_T in [-0.1, 2]` with 106 points. Settings in
`src/co2_continuation_config.jl` are:

| Recurrence setting | Value |
| --- | ---: |
| `Ttr` | 0 |
| `Delta t` | 1 year |
| `stop_at_Delta t` | true |
| `horizon_limit` | 100 |
| `consecutive_lost_steps` | 10,000 |
| `consecutive_recurrences` | 10,000 |
| `consecutive_attractor_steps` | 1,000 |
| `consecutive_basin_steps` | 1,000 |
| `attractor_locate_steps` | 1,000 |
| `store_once_per_cell` | true |

After recurrence discovery and matching, `src/attractor_refinement.jl` verifies
candidate equilibria. Candidates have at most 16 points and diameter at most
0.05 model units (0.5 g/kg). Newton solves from every distinct point and the
centroid must agree within `1e-8` model units, with residual at most `1e-12`
and correction at most `1e-10`. The root must lie within 0.05 model units of
every raw point, preserve the AMOC-strength sign, and have all Jacobian
eigenvalues below `-1e-10` in real part.

Further integrations start from each non-exact raw point and positive and
negative coordinate probes of radius `1e-5` model units. Over a terminal window
of at least one relaxation time and two linear oscillation periods, each
trajectory must stay within both `1e-6` model units (`1e-5` g/kg) of the root
and 1% of its initial distance. Verification lasts at least ten relaxation
times, with additional time for the required decay, capped at 200,000 years;
absolute and relative solver tolerances are `1e-10`. Failed, unstable, ambiguous
or time-limited candidates retain their raw sets. Distinct IDs are not merged
onto a common root, and no singleton representation is forced on a cycle.

The authoritative run verified 95 of 97 attractor sets, including all 48
on-states. The two singleton off-state references at 784 and 798 ppm failed the
strict contraction check and were retained. Its diagnostics and JLD2 cache
preserve the raw sets, analysis references, acceptance/rejection audit, and all
search settings. The cache keys are `raw_attractors_cont`, `attractors_cont`,
`attractor_refinement_audit` and `search_settings`. A compact `search=fp1-...`
signature hashes the recurrence/refinement settings; changes to the algorithm
also require a signature-version change.

`fractions_cont` contains the recurrence-discovery fractions. Refinement occurs
after matching and does not recompute these discovery fractions. The paper
metrics in `nls_measures` use the separate 100×100 initial-condition grid and the
verified analysis references. Both horizons and the figure-data exporter use
the same analysis references. `src/attractors_v2_compat.jl` supplies a narrow,
version-gated workaround for undefined sampler names in the upstream
Attractors 2.0.5 continuation implementation.

## Resilience sampling and horizons

Each on-state is a verified singleton. At each CO2 level, the initial conditions
form a regular 100×100 grid (`RESILIENCE_GRID_RESOLUTION = 100`, 10,000 points)
spanning the closed square of half-width `grid_delta = 0.2` model units (±2 g/kg)
centred on that on-state. Each axis is `range(c - 0.2, c + 0.2; length = 100)`, so
the edges are included and the spacing is 0.4/99 ≈ 0.00404 model units
(4/99 ≈ 0.0404 g/kg). This is the edge-inclusive convention of the Boussinesq
(20×20) and CLIMBER-X (9×9) perturbation grids. The paper figure shows this grid.
`attractor_centered_grid` in `src/attractor_centered_stability.jl` builds the grid,
which Attractors.jl receives as `PrescribedICs`. The grid is the same relative to
the on-state at every CO2 level, and no random numbers are drawn. Because the
resolution is even, the on-state itself is not a grid point; the four nearest points
lie 0.0286 g/kg from it, inside the convergence threshold, and Attractors.jl assigns
them a convergence time of zero.

The global continuation (attractor discovery) uses seed `SEED = 1234`; the
resilience grid uses no seed. `BasinMapProximity` uses
`StrictlyMinimumDistance()`, `Ttr = 0`, a one-year sampling step, and proximity
threshold `epsilon = 0.005` model units (0.05 g/kg). The baseline allows 100,000
checks from the initial perturbation. The second sweep repeats the same
references, grid and settings with 5000 checks. Initial conditions that do
not enter any attractor neighbourhood within the selected horizon are labelled
unassigned (`-1`). The separate auxiliary `FINITE_TIME = 1000` setting affects
`finite_time_basin_stability`, not the paper convergence horizon or basin fraction.

In the random-sample run `full_v2_20261128`, every sampled initial condition in
the 100,000-year sweep was assigned to an attractor; the largest observed
convergence time was 69,235 years. This is a finite-horizon result at the sampled
forcing levels, not a claim about all nearby parameter values or the exact
asymptotic basin. The table below is from the same run.

| CO2 (ppm) | Characteristic return time (yr) | Mean return time, 100,000-year horizon (yr) | On-state fraction, 100,000-year horizon | On-state fraction, 5000-year horizon |
| --- | ---: | ---: | ---: | ---: |
| 905.8 | 6,372 | 17,497 | 0.5202 | 0.0081 |
| 906.64 | 9,799 | 25,730 | 0.4002 | 0.0049 |

The corresponding local resilience values are approximately
`1.56925e-4 yr^-1` and `1.02051e-4 yr^-1`. The small finite-horizon return fractions
reflect slow recovery near the Hopf bifurcation, while many more samples return
within 100,000 years.

## Paper-Facing Metrics

The synthesis CSV exports the following measures for the AMOC-on attractor:

- `amoc_strength_sv`: AMOC strength in Sv.
- `characteristic_return_time`: Attractors.jl characteristic return time.
- `local_resilience`: computed as `1 / characteristic_return_time`.
- `mean_convergence_time`: mean first-entry time into the `epsilon`-neighbourhood
  over the initial conditions that converge to the AMOC-on attractor. Attractors.jl
  divides the summed convergence times by the number of *all* samples, so the
  export divides its value by `basin_stability` (`paper_measure_curve` in
  `src/resilience_sweep.jl`; exact for the uniform weighting used).
- `basin_stability`: fraction of the 10,000 grid initial conditions assigned to the
  AMOC-on attractor.
- `minimal_critical_shock_magnitude`: smallest state-space distance from the
  on-attractor to a grid initial condition assigned away from the on-attractor
  (including unassigned ones). It is resolved only to the 0.04 g/kg grid spacing
  and is an upper bound on the minimum escape amplitude within the square.

Units and conversions:

- `amoc_strength_sv` is in Sverdrups.
- time metrics are in the model-year units used by the scripts.
- salinity-distance metrics are in internal salinity units unless converted;
  multiply by `10` to express them in g/kg.

For paper terminology:

- `basin_stability` is the implemented basin-volume/basin-fraction metric within
  the sampled `+/-2 g/kg` box.
- `minimal_critical_shock_magnitude` is the implemented minimal-critical-shock
  proxy from the finite grid.
- `local_resilience` is the inverse characteristic return time exported from the
  Attractors.jl stability measures. This is the intended local-resilience value
  for the AMOCBox synthesis.

## Figure data and display settings

`scripts/plotting_paper.py` reads canonical basin, trajectory and attractor CSVs
at 280 and 448 ppm. It writes `plots/amocbox_paper.png` and `.pdf` and publishes
the PNG to `../paper/figures/amocbox_paper.png` through `paper_figures.py`.
The shared style comes from `../amoc_plot_style.py`.

The upper panels show the first 2000 years of four stored 3000-year trajectories,
with dashed on/off equilibrium AMOC levels. The lower panels show the full
trajectories in salinity space over the 100×100 resilience grid covering ±2 g/kg
around the on-state. Their initial offsets `(Delta S_N, Delta S_T)` are
`(−1.6,+1.6)`, `(+1.6,+1.6)`, `(−1.6,−1.6)` and `(+1.6,−1.8)` g/kg.
The trajectory output interval is one year. Attractor neighbourhood circles
have radius 0.005 internal units (0.05 g/kg). Both plotted scenarios have
on-state and reversed off-state basins.

The exported basin grids (`basin_{co2}ppm.csv`) use the same initial conditions,
attractors and mapper settings as the 100,000-year resilience sweep:
`epsilon = 0.005` model units (0.05 g/kg), `Ttr = 0` and 100,000 annual checks
from the initial perturbation (`resilience_proximity_options` in
`src/co2_continuation_config.jl`). The shading therefore shows the classification
behind basin volume and minimal critical shock. The grid is recomputed in the
export stage because the sweep cache stores metrics, not per-point labels.

The synthesis figure reads both metric CSVs and the on-state coordinates from
`attractors_{co2}ppm.csv`. It converts the salinity gradient to
`10 * (S_T - S_N)` g/kg and the minimal critical shock to g/kg by multiplying
by 10. Basin fractions are multiplied by the sampled area, 16 (g/kg)².

The current display cutoffs are distinct from data coverage:

| Box curve | Last displayed CO2 (ppm) |
| --- | ---: |
| AMOC strength | 903 |
| Tropical minus North Atlantic salinity | 826 |
| Local resilience | 903 |
| Mean convergence time | 882 |
| Basin volume and minimal critical shock | 906.64 |

The 905.8 and 906.64 ppm points are shown only for basin volume and minimal
critical shock. Local metrics at those levels remain available in the CSV.
Arrows indicate truncated salinity and mean-convergence curves. The dashed
legend is `3-box model, 5000-yr horizon`; over the displayed mean-convergence
range the two horizons coincide. Figure cutoffs do not imply missing metrics.

## Manuscript interpretation

Describe the experiment as a regular 100×100, on-state-centred ±2 g/kg
perturbation grid with an explicit convergence threshold and horizon. The salinity
coordinate is `35 + 10*S_internal` g/kg, while the CO2 label parametrises a
straight interpolation/extrapolation between two calibrated parameter vectors.
Local resilience is the inverse characteristic return time of the verified
on-state. Basin fraction and minimal critical shock concern the sampled region;
mean convergence time is conditional on return. The recurrence-search grid (with
100 random discovery samples per step) and the 100×100 resilience grid, which is
also the displayed basin grid, serve different purposes and have different
settings, as recorded above.
