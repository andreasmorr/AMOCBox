# PAPERINFO: AMOCBox

## Purpose

This file is the paper-facing summary for the AMOCBox submodule. Use it as the
local source of truth when updating `../paper/main.tex`, especially the Methods,
Appendix, synthesis table, and figure captions. It intentionally omits general
usage instructions and keeps only information needed to describe the scientific
experiment.

If this file conflicts with `../paper/main.tex`, prefer this file for the AMOCBox
experiment setup.

The canonical numerical paper results were produced with Attractors 1.36.0.
The default source/environment now targets Attractors 2.0.5, while the original
environment is preserved in `environments/paper-v1/`. The upgrade does not change
the provenance of existing scientific values. The full v2 suite
`full_v2_20261128` is complete, but its exports remain a separate candidate
dataset; the paper still uses the previous `data/paper/` results.

## Module Role In The Paper

AMOCBox provides the conceptual-model member of the AMOC resilience hierarchy. It
uses the reduced three-box AMOC model from Wood/Alkhayuon-style salinity-box
dynamics, represented here as a two-dimensional ODE in North Atlantic and
Tropical Atlantic salinity anomalies.

The submodule contributes:

- a CO2-parameter continuation of the AMOC on-state and other attractors,
- non-local resilience metrics around the AMOC-on attractor,
- the AMOCBox rows of the cross-model resilience synthesis,
- the AMOCBox paper figure showing representative trajectories and basin geometry.

## Source Files

The implemented experiment is defined by:

- `scripts/run_full_suite.jl`
- `scripts/amoc3box_co2_continuation.jl`
- `scripts/amoc3box_finite_horizon_resilience.jl`
- `scripts/amoc3box_export_paper_data.jl`
- `scripts/plotting_paper.py`
- `src/used_dynamical_systems.jl`
- `src/attractor_centered_stability.jl`
- `src/co2_continuation_config.jl`
- `src/resilience_sweep.jl`
- `src/experiment_io.jl`
- `src/attractors_v2_compat.jl`
- `src/attractor_refinement.jl`

Primary paper-facing outputs are in:

- `data/paper/resilience_vs_co2_boxmodel.csv`
- `data/paper/resilience_vs_co2_boxmodel_T5000.csv`
- `data/paper/basin_{co2}ppm.csv`
- `data/paper/trajectories_{co2}ppm.csv`
- `data/paper/attractors_{co2}ppm.csv`
- `plots/amocbox_paper.png`

The complete fresh workflow is
`julia --project=. --startup-file=no scripts/run_full_suite.jl`
from the AMOCBox root. It runs the 52-step discovery and verification, the
100,000-year and 5000-year resilience sweeps, and the basin/trajectory exports
in one Julia process using a frozen source/environment snapshot. Results are
isolated in `data/runs/<run-id>/`, including caches, exports, diagnostics and a
provenance manifest; a nonempty run directory cannot be reused. The
`completion.json` marker is created only after all stages and export checks
pass. Candidate inspection/comparison follows completion. The manuscript
continues to consume `data/paper/` until a completed comparison supports
deliberate adoption of the new results.

The Attractors 2.0.5 run
[`full_v2_20261128`](data/runs/full_v2_20261128/) completed all three stages in
about 94 minutes and passed the export checks: 146 CSVs, 48 on-state CO2 levels,
289 baseline metric rows and 144 finite-horizon rows. The verified fixed-point
references provide finite characteristic return times and local resilience at
905.8 and 906.64 ppm, where the previous dataset had no values. At these two
levels, the baseline mean convergence times change from approximately
15,085 to 17,497 years and 20,760 to 25,730 years; the 5000-year basin fractions
change from 0.0194 to 0.0081 and 0.0125 to 0.0049, respectively. The full
[comparison report](data/runs/full_v2_20261128/comparison/comparison.json)
supports the adoption review. These differences mean the previous results,
environment and test fixtures are retained. Neither the canonical dataset nor
the manuscript or figures has been replaced with these candidate results.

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

## Numerical Solver And Attractor Search

The default `Manifest.toml` fixes Julia 1.11.7, Attractors 2.0.5, and
DynamicalSystems 3.7.0. The paper's original Julia environment is preserved in
`environments/paper-v1/`: Julia 1.11.7, Attractors 1.36.0, and DynamicalSystems
3.6.7, with exact dependency versions. For original reproduction, use the source
at commit `48d61610f72206f873ce58f1d2a994715ec4ddfe` in an isolated checkout and
restore the preserved Project/Manifest there before calling `Pkg.instantiate()`;
see `environments/paper-v1/README.md`. Current v2 scripts and the v1 manifest are
not a supported combination.

The current API uses `BasinMapRecurrences`, `BasinMapProximity`,
`StabilityQuantifiersAccumulator` and `RandomICsSampler`. The v1 names were
`AttractorsViaRecurrences`, `AttractorsViaProximity` and
`StabilityMeasuresAccumulator`, with a sampling function. The convergence cutoff
and conditional-mean normalization described below are retained.

New caches and exports are separated by package version; the paper continues to
read `data/paper/`. The migration includes a narrow workaround for undefined
sampler references in upstream Attractors 2.0.5's continuation function. A new
continuation, both horizon sweeps and exports are required before results can
be attributed to v2. Targeted compatibility checks do not constitute a full
production rerun or resolve the near-Hopf reference issue described below.

Before enabling fixed-point refinement, validation on 2026-11-28 passed
83 migration tests. At six CO2 levels
(280, 448, 896, 903, 905.8 and 906.64 ppm), 64 initial conditions per level
with the original seed indices gave exact v1/v2 agreement for both horizons:
384 initial-condition rows and 603 entries across all 17 metrics, including
NaN/Inf values and IDs. A separate short continuation matched all 12 fraction
rows and 16 attractor-point rows exactly; a reduced run of all three production
scripts also passed. Existing production data/caches and the preserved v1
Project/Manifest passed hash checks. This is targeted compatibility evidence,
not evidence of equality after reference refinement, a full scientific rerun,
or a validation of the legacy near-Hopf reference sets.

The dynamical system is constructed as `CoupledODEs(amoc_rule, u0, params)` with:

- solver: `Rosenbrock23()`,
- absolute tolerance: `1e-7`,
- relative tolerance: `1e-7`,
- initial condition: `SVector(0.0, 0.4)`.

The fixed attractor-search grid used for global continuation is:

- `S_N` in `[-1.0, 1.0]`, 101 grid points,
- `S_T` in `[-0.1, 2.0]`, 106 grid points.

The recurrence mapper options in the continuation script are:

- transient time `Ttr = 0.0`,
- sampling step `Delta t = 1.0`,
- `stop_at_Delta t = true`,
- `horizon_limit = 1e2`,
- `consecutive_lost_steps = 10000`,
- `consecutive_recurrences = 10000`,
- `consecutive_attractor_steps = 1000`,
- `consecutive_basin_steps = 1000`,
- `attractor_locate_steps = 1000`,
- `store_once_per_cell = true`.

These raw discovery settings are retained. A longer `Ttr` or larger
`consecutive_recurrences` can delay premature detection of slow transients, but
does not certify a fixed point. Increasing `attractor_locate_steps` alone does
not remove early stored points: with `store_once_per_cell = true`, the first
point in each visited cell is retained. Setting it to `false` stores additional
points even for an equilibrium.

The current workflow therefore performs guarded fixed-point verification after
raw continuation and matching, before resilience estimation. Candidates have
at most 16 points and diameter at most 0.05 model units (0.5 g/kg). Newton solves
from the centroid and every distinct stored point must agree within `1e-8`
model units, with residual at most `1e-12` and Newton correction at most `1e-10`.
The root must remain within 0.05 model units of every raw point, preserve the
AMOC-strength sign, and have all Jacobian eigenvalues strictly below `-1e-10`
in real part. A centroid alone is never accepted as an equilibrium.

Further integrations start from every non-exact raw point and from positive and
negative coordinate probes of radius `1e-5` model units. Over a terminal window
spanning at least one relaxation time and two linear oscillation periods, every
tested trajectory must stay within both `1e-6` model units (`1e-5` g/kg) of the
root and 1% of its initial distance. Verification lasts at least ten relaxation
times, with extra time as needed for the required decay, and is capped at
200,000 model years; absolute and relative solver tolerances are `1e-10`.
Failed, ambiguous, unstable, or time-limited candidates retain their raw point
sets. Distinct tracked IDs are not merged onto a shared root. This verification
does not alter the 0.05 g/kg convergence threshold used for resilience metrics.

New caches preserve `raw_attractors_cont`, the analysis references in
`attractors_cont`, per-candidate `attractor_refinement_audit` records and
`search_settings`. The audit records rejection reasons, root residuals and
eigenvalues, and each trajectory's terminal-distance checks. A compact
`search=fp1-...` signature hashes all recurrence/refinement settings and separates
these caches from unrefined v2 results; the algorithm version must also be bumped
when its logic changes. The finite-horizon sweep and basin/trajectory exports
consume these same analysis references. Existing paper data remain unchanged
until new candidate results are validated and adopted.

`fractions_cont` retains the original recurrence-discovery fractions; refinement
does not rerun discovery or matching. The paper's non-local metrics are instead
computed in `nls_measures` from the separate attractor-centred ensemble using
the verified analysis references.

Refinement validation on 2026-11-28 passed 152 tests (83 migration and 69
refinement). A fresh full 52-step continuation with 100 initial conditions per
step reproduced the original raw references exactly; 95 of 97 candidates passed
the guard, including all 48 on-states. The 905.8 and 906.64 ppm on-state sets
changed from two and four points to verified singletons; the 903 ppm singleton
was polished. Two already-singleton off-states at 784 and 798 ppm failed the
strict contraction check and were preserved unchanged, as were all tested cycle
counterexamples. A reduced three-script workflow (eight samples, two CO2 levels)
passed, including JLD2 round-tripping of raw/refined references, audit and settings.
These validation checks preceded the completed full suite described above and
left the original production data unchanged. The refined references have not
yet been adopted into the canonical paper results.

The proximity threshold used by the main resilience calculation is
`epsilon = 0.005` internal salinity units, i.e. `0.05 g/kg`.

## CO2 Forcing Coordinate

The experiment does not prescribe independent model configurations for every
CO2 level. It constructs a linear parameter curve between the 1xCO2 and 2xCO2
parameter vectors:

```text
params(t) = params_1x + t * (params_2x - params_1x)
```

The coordinate mapping used for labels is:

```text
CO2(t) = 280 ppm + t * (560 ppm - 280 ppm)
       = 280 ppm + 280 ppm * t
```

Key values:

- `t = 0`: 1xCO2, 280 ppm.
- `t = 1`: 2xCO2, 560 ppm.
- `t > 1`: linear extrapolation beyond the 2xCO2 parameter vector.

Continuation settings (defined in `src/co2_continuation_config.jl`):

- `T_START = 0.0`,
- `T_END = 2.4`,
- `T_STEP = 0.05`,
- `T_REFINE = [2.225, 2.235, 2.238]`: three extra points at 903, 905.8 and
  906.64 ppm,
  between the last regular on-state step (896 ppm, `t = 2.2`) and 910 ppm
  (`t = 2.25`), where the on-state is no longer found. The on-state fixed point
  loses stability in a Hopf bifurcation (complex eigenvalue pair crossing the
  imaginary axis) at `t ≈ 2.2435` (≈ 908.2 ppm); beyond 906.64 ppm convergence
  from the ±2 g/kg box exceeds the 100,000-year limit;
- 52 continuation points in total: 49 regular points from 280 ppm to 952 ppm
  (14 ppm spacing) plus 903, 905.8 and 906.64 ppm.

Current canonical paper outputs (the completed v2 candidate has additional local
metrics at the last two on-state levels):

- complete paper-facing resilience metrics are available from 280 ppm through
  906.64 ppm, corresponding to `t = 0.0` through `t = 2.238` (48 CO2 levels),
  except `characteristic_return_time` / `local_resilience`, which the run
  returned as NaN at 905.8 and 906.64 ppm and therefore end at 903 ppm;
- the synthesis figure shows the 905.8 and 906.64 ppm points only in the basin-volume and
  minimal-critical-shock panels (e, f), to show their eventual sharp decrease;
- `amoc_strength_sv` in `resilience_vs_co2_boxmodel.csv` has one additional
  row at 910 ppm (`t = 2.25`). At that step only the off-state is found, so the
  value (about -7.6 Sv) is the off-state overturning, explicitly labelled
  `attractor = off`; the synthesis figure excludes it from the on-state curve;
- basin, trajectory, and attractor CSVs are exported from 280 ppm through
  906.64 ppm (file tags `906ppm`, `907ppm`).

When writing the paper, do not state that all resilience metrics are available
through 952 ppm.

**Legacy results near the Hopf bifurcation:** the read-only audit of
2026-11-28 found that the cached on-state references contain two points at
905.8 ppm and four at 906.64 ppm. Both horizon sweeps centre their sampling box
on the reference centroid and test proximity to the full saved point set.
The reference spread is not negligible relative to the 0.05 g/kg threshold,
so these last two levels must not be described as having been evaluated against
a single verified fixed point. The completed v2 suite quantifies changes from
using verified references, as summarized above. Automatic refinement does not
retroactively correct the old cached references or the current paper metrics;
adoption of the new results remains pending.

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

## Resilience Sampling

The continuation first identifies attractors using `global_continuation` with
`BasinMapRecurrences` (`AttractorsViaRecurrences` in the original v1 run) and
`AttractorSeedContinueMatch`.

The AMOC-on attractor ID is chosen as the attractor with the highest AMOC
strength at the first nonempty continuation step. Subsequent resilience metrics
are evaluated for this on-attractor while it remains present.

For the resilience metrics, the code does not sample from the fixed global
attractor-search grid. Instead, it uses a custom attractor-centered sampler:

- at each CO2 step, compute the centroid of the AMOC-on attractor;
- build a local rectangular sampling box centered on that centroid;
- half-width: `grid_delta = 0.2` internal salinity units, i.e. `+/-2 g/kg`;
- grid spacing used to define the sampling region: `grid_step = 0.02` internal
  salinity units, i.e. `0.2 g/kg`;
- random samples per parameter step: `RESILIENCE_SAMPLES = 10000`;
- sampling distribution: `Attractors.EverywhereUniform()`;
- random seeds: fixed for reproducibility; the global-continuation sampler uses
  `SEED = 1234` and the resilience sampler at continuation step `i` uses
  `SEED + i` (defined in `src/co2_continuation_config.jl`);
- auxiliary finite-time basin-stability horizon: `FINITE_TIME = 1000.0`;
  this affects `finite_time_basin_stability`, not the convergence cutoff or the
  paper's `basin_stability` and conditional mean convergence time;
- convergence limit: `consecutive_lost_steps = 100_000` steps of `Delta t = 1`,
  i.e. an initial condition must come within `epsilon` of an attractor within
  100,000 model years, otherwise it is counted as unassigned. Near the end of
  the on-branch the on-state decays very slowly (e-folding time about 3000
  model years at 903 ppm, 6400 at 905.8 ppm and 9800 at 906.64 ppm) and
  convergence takes up to about 18,000 model years at 903 ppm and roughly
  40,000 at 905.8 ppm and 70,000 at 906.64 ppm, so
  the Attractors.jl default of 10,000 is not sufficient there. A second sweep
  (`scripts/amoc3box_finite_horizon_resilience.jl`) repeats basin stability,
  mean convergence time and minimal critical shock with a 5000-year cutoff,
  on the same attractors and seeded initial conditions;
- distance object: `StrictlyMinimumDistance()`;
- proximity threshold: `epsilon = 0.005` internal salinity units, i.e. `0.05 g/kg`.

This setup means that the reported non-local resilience metrics describe the
AMOC-on basin in a local `+/-2 g/kg` salinity-perturbation box around the current
on-state, not in a fixed global rectangle.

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
- `basin_stability`: fraction of sampled initial conditions assigned to the
  AMOC-on attractor.
- `minimal_critical_shock_magnitude`: smallest sampled state-space distance from
  the on-attractor to an initial condition assigned away from the on-attractor.

Units and conversions:

- `amoc_strength_sv` is in Sverdrups.
- time metrics are in the model-year units used by the scripts.
- salinity-distance metrics are in internal salinity units unless converted;
  multiply by `10` to express them in g/kg.

For paper terminology:

- `basin_stability` is the implemented basin-volume/basin-fraction metric within
  the sampled `+/-2 g/kg` box.
- `minimal_critical_shock_magnitude` is the implemented minimal-critical-shock
  proxy from the finite sample.
- `local_resilience` is the inverse characteristic return time exported from the
  Attractors.jl stability measures. This is the intended local-resilience value
  for the AMOCBox synthesis.

## Paper Figure

`scripts/plotting_paper.py` produces `plots/amocbox_paper.png`, a four-panel
figure with two CO2 columns: 280 ppm (`t = 0.0`, left) and 448 ppm
(`t = 0.6`, right).

- Top row (a, b): AMOC strength `q(t)` in Sv for four representative perturbed
  trajectories (the first 2000 of the stored 3000 model years), plus dashed
  horizontal reference lines at the on-state (blue) and off-state (orange-red)
  equilibrium AMOC strengths.
- Bottom row (c, d): the same trajectories in the `(S_N, S_T)` salinity plane,
  with tick labels converted from internal units to g/kg. A `60 x 60` basin
  grid, centred on the on-attractor over a ±2 g/kg window, is shaded by
  attractor: pale blue for the on-state basin and pale orange for the off-state
  basin. Trajectory start points are marked, and neighbourhood circles of
  radius 0.05 g/kg are drawn around the on-state (blue) and off-state
  (orange-red).

The 3-box model is genuinely bistable across this forcing range, so both
columns show both an on-state and an off-state basin.

## Paper Figure Data

The AMOCBox paper figure is produced by `scripts/plotting_paper.py`.

Current plotted scenarios:

- 280 ppm (`t = 0.0`),
- 448 ppm (`t = 0.6`).

For each exported CO2 level, `scripts/amoc3box_export_paper_data.jl` writes:

- `attractors_{co2}ppm.csv`: on/off attractor centroids and AMOC strength,
- `basin_{co2}ppm.csv`: a `60 x 60` basin grid,
- `trajectories_{co2}ppm.csv`: four representative perturbed trajectories.

The figure basin grid is centered on the on-attractor with:

- grid half-width `BASIN_DELTA = 0.2` internal salinity units (`+/-2 g/kg`),
- grid resolution `GRID_RES = 60` in each direction.

The four representative trajectories start at salinity offsets
`(Delta S_N, Delta S_T) = (−1.6,+1.6), (+1.6,+1.6), (−1.6,−1.6), (+1.6,−1.8)`
g/kg from the on-attractor centre. The 1.6 g/kg offsets equal
`0.8 * BASIN_DELTA = 0.16` internal units; the fourth trajectory's Tropical
Atlantic offset is `−0.9 * BASIN_DELTA = −0.18` internal units.

Trajectory output settings:

- integration length `T_MAX = 3000.0` model years,
- output interval `DT_TRAJ = 1.0` model year.

The attractor-neighborhood circles drawn in the plot have radius `0.005`
internal salinity units, i.e. `0.05 g/kg`.

Implementation note: the export helper constructs systems through
`amoc3box_at_t(t)`, whose proximity threshold is `epsilon = 0.01` internal units
for the exported basin classification. The main resilience metrics use
`epsilon = 0.005`. The exported basin classification allows
`consecutive_lost_steps = 100_000` checks after a transient `Ttr = 4000` for
`t > 0`, hence up to 104,000 model years in total there. The resilience sweeps
use `Ttr = 0`, so their 100,000- and 5000-year cutoffs are measured from the
initial perturbation. The export threshold and transient are retained for
comparison with the existing figure data.

## Recommended Paper Wording

Short methods wording:

> We analyse the reduced three-box AMOC model as a two-dimensional ODE in North
> Atlantic and Tropical Atlantic salinity anomalies. The model is continued along
> a linear parameter path between published 1xCO2 and 2xCO2 parameter vectors,
> labelled by the coordinate CO2(t) = 280 ppm + 280 ppm t. At each continuation
> step, we identify the AMOC-on attractor as the attractor with the largest
> overturning strength and evaluate resilience metrics from initial conditions
> sampled uniformly in a +/-2 g/kg box centered on that attractor.

Metric wording:

> Basin volume is represented by the fraction of sampled initial conditions in
> this on-state-centered perturbation box that return to the AMOC-on attractor.
> Mean convergence time and minimal critical shock are computed from the same
> sampled ensemble using the Attractors.jl stability-measure accumulator. Local
> resilience is reported as the inverse characteristic return time.

Figure-caption wording:

> AMOCBox trajectories and basin geometry are shown at 280 ppm and 448 ppm along
> the continuation. Phase-space axes are the North Atlantic and Tropical Atlantic
> salinity coordinates, converted from internal anomaly units to g/kg by
> `S_plot = 35 + 10 S_internal`.

## Do Not Say

- Do not say the AMOCBox resilience metrics were computed every 30 ppm or only
  over 285-480 ppm; the implemented continuation uses 14 ppm nominal spacing
  from the `t` step of 0.05, plus refinement points at 903, 905.8 and 906.64 ppm.
- Do not say the complete resilience curves extend to 952 ppm; the complete
  paper-facing metric range ends at 906.64 ppm.
- Do not treat the 910 ppm `amoc_strength_sv` value as an on-state AMOC
  strength; it is the off-state value at the first step without an on-state.
- Do not describe the perturbation sampling for resilience metrics as a fixed
  global grid. It is attractor-centered at every CO2 step.
- Do not describe the implemented salt-conservation diagnostic as Southern Ocean
  salinity. In the code, `S_IP` is diagnostic while `S_S` and `S_B` are
  prescribed.
- Do not describe `local_resilience` as a separately hand-coded Jacobian
  calculation in this repository. It is exported as `1 / characteristic_return_time`.

