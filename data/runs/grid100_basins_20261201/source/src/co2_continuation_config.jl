"""
    co2_continuation_config.jl

Shared definition of the CO₂ continuation used by

    scripts/amoc3box_co2_continuation.jl   (runs the continuation, writes the JLD2 cache)
    scripts/amoc3box_export_paper_data.jl  (reads the JLD2 cache)

Both scripts include this file so that the parameter path and the
`produce_or_load` configuration (and hence the cache file name) cannot drift
apart.

Parameter path:  params(t) = params_1x + t * (params_2x - params_1x)
CO₂ label:       CO₂(t)    = 280 ppm + 280 ppm * t
"""

const T_START = 0.0    # 1xCO2 (280 ppm)
const T_END   = 2.4    # extrapolation beyond 2xCO2 (952 ppm)
const T_STEP  = 0.05   # regular spacing (14 ppm)

# Extra continuation points inserted between the regular steps.
# t = 2.225 (903 ppm), t = 2.235 (905.8 ppm) and t = 2.238 (906.64 ppm) resolve
# the end of the AMOC-on
# branch between 896 ppm (t = 2.20) and 910 ppm (t = 2.25), where the on-state
# is no longer found. The on-state fixed point loses stability in a Hopf
# bifurcation at t ≈ 2.2435 (≈ 908.2 ppm); t = 2.235 and 2.238 lie close enough
# to it that the shrinking on-state basin shows in basin volume and minimal
# critical shock, while convergence from the ±2 g/kg box still fits within
# CONSECUTIVE_LOST_STEPS (e-folding time ≈ 6400 yr at t = 2.235 and ≈ 9800 yr
# at t = 2.238, where the slowest samples need ≈ 70,000 yr; at t = 2.24 they
# would need ≈ 120,000 yr).
# Refinement points lie between the regular steps t = 2.20 and 2.25. The
# resilience initial conditions form a deterministic grid around each on-state,
# so they do not depend on the step index.
const T_REFINE = [2.225, 2.235, 2.238]

const CONTINUATION_SAMPLES = 100
# Resilience initial conditions: a regular RESILIENCE_GRID_RESOLUTION ×
# RESILIENCE_GRID_RESOLUTION grid spanning the ±2 g/kg square around each
# on-state, edges included (spacing 4/99 g/kg ≈ 0.04 g/kg). No random draws.
const RESILIENCE_GRID_RESOLUTION = 100
const RESILIENCE_SAMPLES   = RESILIENCE_GRID_RESOLUTION^2   # 10,000 initial conditions
# Half-width of that square in model units (0.2 = ±2 g/kg). The exported paper
# basin grids use the same grid, so the figure shows the resilience ensemble.
const RESILIENCE_GRID_DELTA = 0.2

"""
    resilience_proximity_options(cutoff_years)

`BasinMapProximity` settings shared by the resilience sweeps and the exported
paper basin grids: annual checks from the perturbation itself (no transient) for
at most `cutoff_years` years. The proximity threshold ε = 0.005 model units
(0.05 g/kg) comes from `amoc3box_1xco2()`.
"""
resilience_proximity_options(cutoff_years::Integer) = (;
    Ttr                    = 0.0,
    Δt                     = 1.0,
    stop_at_Δt             = true,
    horizon_limit          = 1e2,
    consecutive_lost_steps = cutoff_years,   # steps of Δt = 1 year
)
const FINITE_TIME          = 1000.0
const COMPUTE_STABILITY    = true   # set false to skip stability measures (faster)

# Seed of the random initial conditions of the global continuation (attractor
# discovery). The resilience measures use the deterministic grid above and draw
# no random numbers. With a fixed seed the whole run is reproducible (all
# mappers used here are single-threaded).
const SEED = 1234

# Maximum number of Δt = 1 yr steps an initial condition may take to come within
# ε of an attractor before BasinMapProximity labels it unassigned (-1).
# Near the end of the on-branch the on-state decays very slowly (e-folding time
# ≈ 3000 yr at 903 ppm and ≈ 6400 yr at 905.8 ppm) and convergence from the
# ±2 g/kg box takes up to ≈ 18,000 yr at 903 ppm, ≈ 40,000 yr at 905.8 ppm and
# ≈ 70,000 yr at 906.64 ppm;
# the Attractors.jl default of 10,000 left ~25% of the samples at 903 ppm
# unassigned. 100,000 leaves a margin at 906.64 ppm and does not change any
# earlier step, where all samples converge well within 50,000 yr.
# Used for the resilience measures and the exported basins.
const CONSECUTIVE_LOST_STEPS = 100_000

# Finite convergence cutoff (years) of the repeated sweep in
# scripts/amoc3box_finite_horizon_resilience.jl, matching the 5000-year analysis
# horizon of the Boussinesq and CLIMBER-X experiments. Not part of
# continuation_config(), so it leaves the continuation cache name unchanged.
const FINITE_HORIZON_YEARS = 5_000

const CO2_1X = 280.0   # ppm, pre-industrial
const CO2_2X = 560.0   # ppm, 2×CO₂

const T_VALUES   = sort(unique(vcat(collect(range(T_START, T_END; step = T_STEP)), T_REFINE)))
const CO2_VALUES = CO2_1X .+ T_VALUES .* (CO2_2X - CO2_1X)

using SHA: sha256

"""Raw recurrence discovery settings, before guarded fixed-point refinement."""
recurrence_options() = (;
    Ttr = 0.0,
    Δt = 1.0,
    stop_at_Δt = true,
    horizon_limit = 1e2,
    consecutive_lost_steps = 10_000,
    consecutive_recurrences = 10_000,
    consecutive_attractor_steps = 1_000,
    consecutive_basin_steps = 1_000,
    attractor_locate_steps = 1_000,
    store_once_per_cell = true,
)

"""Acceptance limits for verified fixed points; state distances are in model units."""
attractor_refinement_options() = (;
    candidate_max_points = 16,
    candidate_max_diameter = 0.05,
    max_root_distance = 0.05,
    root_residual_tolerance = 1e-12,
    root_position_tolerance = 1e-10,
    root_agreement_tolerance = 1e-8,
    newton_max_iterations = 40,
    newton_max_backtracks = 20,
    jacobian_condition_limit = 1e12,
    stability_margin = 1e-10,
    trajectory_tolerance = 1e-6,
    contraction_factor = 0.01,
    local_probe_radius = 1e-5,
    minimum_relaxation_times = 10.0,
    tail_relaxation_times = 1.0,
    tail_periods = 2.0,
    samples_per_timescale = 32,
    max_verification_time = 200_000.0,
    verification_abstol = 1e-10,
    verification_reltol = 1e-10,
)

"""Compact cache identity: bump fp1 if the refinement algorithm itself changes."""
function attractor_search_signature(;
    recurrence = recurrence_options(), refinement = attractor_refinement_options(),
)
    settings = String["verified-fixedpoints-v1"]
    for (section, options) in (("recurrence", recurrence), ("refinement", refinement))
        for key in sort!(collect(keys(options)); by = string)
            push!(settings, "$section.$key=$(repr(options[key]))")
        end
    end
    return "fp1-" * bytes2hex(sha256(join(settings, "\n")))[1:16]
end

attractor_search_settings() = Dict(
    "algorithm" => "verified-fixedpoints-v1",
    "signature" => attractor_search_signature(),
    "recurrence" => Dict(string(k) => v for (k, v) in pairs(recurrence_options())),
    "refinement" => Dict(string(k) => v for (k, v) in pairs(attractor_refinement_options())),
)

"""
    continuation_config() → Dict

Configuration passed to DrWatson's `produce_or_load`. Every entry is a scalar
or string so that DrWatson includes it in the cache file name; in particular
`T_refine` makes the cache name change whenever the refinement points change.
The compact `search` signature also separates settings for automatic attractor
refinement, and `resilience_grid` separates the grid-sampled resilience caches
from earlier caches built from random initial conditions.
"""
function continuation_config()
    config = Dict(
    "T_start"              => T_START,
    "T_end"                => T_END,
    "T_step"               => T_STEP,
    "T_refine"             => join(string.(T_REFINE), ","),
    "continuation_samples" => CONTINUATION_SAMPLES,
    "resilience_grid"      => "$(RESILIENCE_GRID_RESOLUTION)x$(RESILIENCE_GRID_RESOLUTION)",
    "finite_time"          => FINITE_TIME,
    "compute_stability"    => COMPUTE_STABILITY,
    "seed"                 => SEED,
    "consecutive_lost_steps" => CONSECUTIVE_LOST_STEPS,
    "search" => attractor_search_signature(),
    )
    return config
end
