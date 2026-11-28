"""
    amoc3box_co2_continuation.jl

Global continuation of the 3-box AMOC model along a linear parameter curve
that interpolates from the 1xCO2 parameter vector to the 2xCO2 vector and
then extrapolates further in the same direction.

Parameter curve:
  params(t) = params_1x + t * (params_2x - params_1x)
  t = 0   → 1xCO2 (pre-industrial baseline)
  t = 1   → 2xCO2 (~2°C warmer)
  t > 1   → extrapolation beyond 2xCO2

The t grid (regular 0.05 spacing plus refinement points such as t = 2.225,
i.e. 903 ppm, t = 2.235, i.e. 905.8 ppm, and t = 2.238, i.e. 906.64 ppm) and all sampling settings are defined in
src/co2_continuation_config.jl, which is shared with the export script.

Attractors are tracked by global continuation; stability / resilience measures
are computed at each step and exported for the paper synthesis figure.

Run from the project root:
    julia --project scripts/amoc3box_co2_continuation.jl
"""

using DrWatson
@quickactivate "AMOCResilience"

include(srcdir("used_dynamical_systems.jl"))
include(srcdir("attractor_centered_stability.jl"))
include(srcdir("co2_continuation_config.jl"))
include(srcdir("resilience_sweep.jl"))   # make_co2_pcurve, find_on_id, resilience_sweep, ...

using DynamicalSystems
using Attractors
using Statistics

# ─────────────────────────────────────────────────────────────────────────────
# Build the multi-parameter curve (make_co2_pcurve in src/resilience_sweep.jl)
# ─────────────────────────────────────────────────────────────────────────────

const pcurve     = make_co2_pcurve(amoc_params_1xco2, amoc_params_2xco2, T_VALUES)

# ─────────────────────────────────────────────────────────────────────────────
# Dynamical system (base = 1xCO2; continuation updates params from there)
# ─────────────────────────────────────────────────────────────────────────────

ds, grid, proximity = amoc3box_1xco2()

sampler, = statespace_sampler(grid, SEED)   # seeded → reproducible continuation

recurrence_kw = Dict(
    :Ttr                         => 0.0,
    :Δt                          => 1.0,
    :stop_at_Δt                  => true,
    :horizon_limit               => 1e2,
    :consecutive_lost_steps      => 10_000,
    :consecutive_recurrences     => 10_000,
    :consecutive_attractor_steps => 1_000,
    :consecutive_basin_steps     => 1_000,
)

# ─────────────────────────────────────────────────────────────────────────────
# Run (or load cached) continuation + stability measures
# ─────────────────────────────────────────────────────────────────────────────

config = continuation_config()

data, _ = produce_or_load(
    datadir("co2_continuation"), config;
    suffix = "jld2",
) do _

    mapper = AttractorsViaRecurrences(ds, grid; recurrence_kw...)
    ascm   = AttractorSeedContinueMatch(mapper)

    @info "Running CO2-trajectory global continuation..."
    fractions_cont, attractors_cont = global_continuation(
        ascm, pcurve, sampler;
        samples_per_parameter = CONTINUATION_SAMPLES,
    )

    # Identify AMOC-on attractor ID here so it is available inside produce_or_load
    on_id_inner = find_on_id(attractors_cont, copy(amoc_params_1xco2))

    nls_measures = if COMPUTE_STABILITY
        @info "Computing stability measures along continuation (attractor-centred sampling)..."
        # Same settings as amoc3box_finite_horizon_resilience.jl, which repeats
        # the sweep with a finite convergence cutoff (src/resilience_sweep.jl).
        resilience_sweep(ds, attractors_cont, pcurve, on_id_inner, proximity.ε;
                         cutoff_years = CONSECUTIVE_LOST_STEPS)
    else
        Dict{String, Any}()
    end

    @strdict fractions_cont attractors_cont nls_measures
end

fractions_cont  = data["fractions_cont"]
attractors_cont = data["attractors_cont"]
nls_measures    = data["nls_measures"]
n_steps         = length(T_VALUES)

on_id = find_on_id(attractors_cont, copy(amoc_params_1xco2))

# Last step at which the on-state attractor is still present
last_on = last_on_step(attractors_cont, on_id)

# ─────────────────────────────────────────────────────────────────────────────
# AMOC strength curve along t
# ─────────────────────────────────────────────────────────────────────────────

function amoc_q_along_pcurve(attractors_cont, pcurve, params_base)
    qs    = fill(NaN, length(attractors_cont))
    on_id = nothing

    for (i, (atts, updates)) in enumerate(zip(attractors_cont, pcurve))
        isempty(atts) && continue
        p = copy(params_base)
        for (idx, val) in updates
            p[idx] = val
        end

        id_q = [(id, amoc_strength(vec(mean(Matrix(att); dims = 1)), p))
                for (id, att) in atts if !isempty(att)]
        isempty(id_q) && continue

        if on_id === nothing
            on_id = id_q[argmax(last.(id_q))][1]
        end

        if any(id == on_id for (id, _) in id_q)
            qs[i] = first(q for (id, q) in id_q if id == on_id)
        else
            qs[i] = id_q[argmax(last.(id_q))][2]
        end
    end
    return qs
end

q_curve = amoc_q_along_pcurve(attractors_cont, pcurve, copy(amoc_params_1xco2))

# ─────────────────────────────────────────────────────────────────────────────
# Summary
# ─────────────────────────────────────────────────────────────────────────────

println("\n=== CO2 Trajectory Continuation Summary ===")
println("t range: $T_START → $T_END, step $T_STEP, refinement points $T_REFINE ($(length(T_VALUES)) steps)")
println("  t=0 : 1xCO2 (pre-industrial)")
println("  t=1 : 2xCO2 (~2°C warmer)")
println("Continuation samples : $CONTINUATION_SAMPLES per step")
println("Resilience samples   : $(COMPUTE_STABILITY ? RESILIENCE_SAMPLES : "skipped")")
println()

if COMPUTE_STABILITY
    bs = measure_curve(nls_measures, "basin_stability", on_id, n_steps)
    valid_bs = findall(!isnan, bs)
    if !isempty(valid_bs)
        zero_idx = findfirst(v -> v < 0.01, bs[valid_bs])
        if !isnothing(zero_idx)
            t_tip = T_VALUES[valid_bs[zero_idx]]
            println("AMOC-on basin stability → 0 near t ≈ $t_tip")
            println("  (1xCO2=0, 2xCO2=1 → $(round((t_tip-T_START)/(1.0-T_START)*100; digits=1))% along 1x→2x trajectory)")
        else
            println("AMOC-on attractor persists across full parameter range.")
        end
    end
end
println("AMOC-on last present at step $(last_on) / $(n_steps) (t = $(T_VALUES[last_on]))")

# ─────────────────────────────────────────────────────────────────────────────
# Export resilience metrics to CSV for synthesis figure
# ─────────────────────────────────────────────────────────────────────────────
using CSV, DataFrames

rows = DataFrame(
    co2_ppm             = Float64[],
    t_param             = Float64[],
    measure             = String[],
    value               = Float64[],
    attractor           = String[],
)

# AMOC strength curve (convert m³/s → Sv: 1 Sv = 1e6 m³/s)
for (i, co2) in enumerate(CO2_VALUES)
    if !isnan(q_curve[i])
        push!(rows, (co2, T_VALUES[i], "amoc_strength_sv", q_curve[i] / 1e6, "on"))
    end
end

# Resilience measures — only the four used in the paper synthesis figure
const CSV_MEASURES = [
    "characteristic_return_time",
    "mean_convergence_time",
    "basin_stability",
    "minimal_critical_shock_magnitude",
]

if COMPUTE_STABILITY
    for mname in CSV_MEASURES
        cv = paper_measure_curve(nls_measures, mname, on_id, n_steps)   # see src/resilience_sweep.jl
        for (i, co2) in enumerate(CO2_VALUES)
            if !isnan(cv[i]) && i <= last_on
                push!(rows, (co2, T_VALUES[i], mname, cv[i], "on"))
            end
        end
    end

    # local_resilience = 1 / characteristic_return_time (avoid changing Attractors.jl source)
    crt_cv = measure_curve(nls_measures, "characteristic_return_time", on_id, n_steps)
    for (i, co2) in enumerate(CO2_VALUES)
        if !isnan(crt_cv[i]) && i <= last_on && crt_cv[i] > 0
            push!(rows, (co2, T_VALUES[i], "local_resilience", 1.0 / crt_cv[i], "on"))
        end
    end
end

csv_path = datadir("paper", "resilience_vs_co2_boxmodel.csv")
mkpath(datadir("paper"))
CSV.write(csv_path, rows)
@info "Resilience CSV saved to: $csv_path"
