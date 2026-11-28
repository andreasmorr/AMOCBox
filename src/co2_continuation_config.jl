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
# critical shock, while convergence from the ±2 psu box still fits within
# CONSECUTIVE_LOST_STEPS (e-folding time ≈ 6400 yr at t = 2.235 and ≈ 9800 yr
# at t = 2.238, where the slowest samples need ≈ 70,000 yr; at t = 2.24 they
# would need ≈ 120,000 yr).
# Refinement points are appended after 2.225 in increasing t, which leaves the
# step index i (and hence the per-step resilience seed SEED + i) of every
# earlier step unchanged.
const T_REFINE = [2.225, 2.235, 2.238]

const CONTINUATION_SAMPLES = 100
const RESILIENCE_SAMPLES   = 10_000
const FINITE_TIME          = 1000.0
const COMPUTE_STABILITY    = true   # set false to skip stability measures (faster)

# Base seed for all random initial-condition sampling. The global-continuation
# sampler uses SEED; the attractor-centred resilience sampler at continuation
# step i uses SEED + i. With a fixed seed the whole run is reproducible
# (all mappers used here are single-threaded).
const SEED = 1234

# Maximum number of Δt = 1 yr steps an initial condition may take to come within
# ε of an attractor before AttractorsViaProximity labels it unassigned (-1).
# Near the end of the on-branch the on-state decays very slowly (e-folding time
# ≈ 3000 yr at 903 ppm and ≈ 6400 yr at 905.8 ppm) and convergence from the
# ±2 psu box takes up to ≈ 18,000 yr at 903 ppm, ≈ 40,000 yr at 905.8 ppm and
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

"""
    continuation_config() → Dict

Configuration passed to DrWatson's `produce_or_load`. Every entry is a scalar
or string so that DrWatson includes it in the cache file name; in particular
`T_refine` makes the cache name change whenever the refinement points change.
"""
continuation_config() = Dict(
    "T_start"              => T_START,
    "T_end"                => T_END,
    "T_step"               => T_STEP,
    "T_refine"             => join(string.(T_REFINE), ","),
    "continuation_samples" => CONTINUATION_SAMPLES,
    "resilience_samples"   => RESILIENCE_SAMPLES,
    "finite_time"          => FINITE_TIME,
    "compute_stability"    => COMPUTE_STABILITY,
    "seed"                 => SEED,
    "consecutive_lost_steps" => CONSECUTIVE_LOST_STEPS,
)
