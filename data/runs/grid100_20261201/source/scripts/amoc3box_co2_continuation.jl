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
are computed at each step on a regular 100 × 100 grid of initial conditions over
the ±2 g/kg square around the on-state and exported for the paper synthesis figure.

New calculations use the Attractors 2.0.5 cache namespace and write review exports
to data/exports/attractors-2.0.5.
Canonical data/paper files require a separate, deliberate publication step.
After recurrence matching, small candidate clouds are replaced by singleton
references only when root, stability, branch, and trajectory checks pass.
The cache retains raw attractors, verification diagnostics, and search settings.

Run from the project root:
    julia --project scripts/amoc3box_co2_continuation.jl
"""

using DrWatson
@quickactivate "AMOCResilience"

include(srcdir("used_dynamical_systems.jl"))
include(srcdir("attractor_centered_stability.jl"))
include(srcdir("co2_continuation_config.jl"))
include(srcdir("experiment_io.jl"))
include(srcdir("attractors_v2_compat.jl"))
include(srcdir("attractor_refinement.jl"))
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

sampler = RandomICsSampler(seeded_box_sampler(grid, SEED), CONTINUATION_SAMPLES)

recurrence_kw = recurrence_options()

# ─────────────────────────────────────────────────────────────────────────────
# Run (or load cached) continuation + stability measures
# ─────────────────────────────────────────────────────────────────────────────

config = continuation_config()

data, _ = experiment_cache("co2_continuation", config) do _

    mapper = BasinMapRecurrences(ds, grid; recurrence_kw...)
    ascm   = AttractorSeedContinueMatch(mapper)

    @info "Running CO2-trajectory global continuation..."
    show_progress = get(ENV, "AMOCBOX_SHOW_PROGRESS", "true") != "false"
    continuation = amoc_global_continuation(ascm, pcurve, sampler; show_progress)
    fractions_cont = continuation.fractions
    raw_attractors_cont = continuation.attractors
    search_settings = attractor_search_settings()
    refinement_options = AttractorRefinementOptions(; attractor_refinement_options()...)
    # Keep the AMOC circulation branch and the already matched attractor IDs.
    same_amoc_branch = (root, raw, parameters) -> all(
        sign(amoc_strength(root, parameters)) == sign(amoc_strength(u, parameters)) for u in raw
    )
    @info "Verifying candidate fixed points before computing resilience..."
    attractors_cont, attractor_refinement_audit = refine_continuation_attractors(
        ds, raw_attractors_cont, pcurve;
        options = refinement_options, branch_check = same_amoc_branch,
    )
    accepted_count = count(a -> a["accepted"], attractor_refinement_audit)
    @info "Verified $accepted_count fixed-point candidates; all other raw point sets are retained."
    errors = count(a -> a["reason"] == "verification_error", attractor_refinement_audit)
    errors > 0 && @warn "Fixed-point verification encountered $errors errors; inspect attractor_refinement_audit before using the results."

    # Identify AMOC-on attractor ID here so it is available inside produce_or_load
    on_id_inner = find_on_id(attractors_cont, copy(amoc_params_1xco2))

    nls_measures = if COMPUTE_STABILITY
        @info "Computing stability measures along continuation (attractor-centred $(RESILIENCE_GRID_RESOLUTION)×$(RESILIENCE_GRID_RESOLUTION) grid)..."
        # Same settings as amoc3box_finite_horizon_resilience.jl, which repeats
        # the sweep with a finite convergence cutoff (src/resilience_sweep.jl).
        resilience_sweep(ds, attractors_cont, pcurve, on_id_inner, proximity.ε;
                         cutoff_years = CONSECUTIVE_LOST_STEPS, show_progress)
    else
        Dict{String, Any}()
    end

    @strdict fractions_cont raw_attractors_cont attractors_cont attractor_refinement_audit search_settings nls_measures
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
resilience_label = COMPUTE_STABILITY ?
    "$(RESILIENCE_GRID_RESOLUTION)×$(RESILIENCE_GRID_RESOLUTION) grid ($(RESILIENCE_SAMPLES) initial conditions) per step" :
    "skipped"
println("Resilience ICs       : $resilience_label")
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
            println("Sampled on-state basin fraction stays above 0.01 where the on-state is present.")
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

# AMOC strength curve (convert m³/s → Sv: 1 Sv = 1e6 m³/s).
# After the tracked on-attractor disappears, q_curve retains the off-state
# fallback. Keep that observation, but label its branch explicitly.
for (i, co2) in enumerate(CO2_VALUES)
    if !isnan(q_curve[i])
        state = haskey(attractors_cont[i], on_id) && !isempty(attractors_cont[i][on_id]) ? "on" : "off"
        push!(rows, (co2, T_VALUES[i], "amoc_strength_sv", q_curve[i] / 1e6, state))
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

csv_path = joinpath(experiment_output_directory(), "resilience_vs_co2_boxmodel.csv")
mkpath(experiment_output_directory())
CSV.write(csv_path, rows)
@info "Resilience CSV saved to: $csv_path"
