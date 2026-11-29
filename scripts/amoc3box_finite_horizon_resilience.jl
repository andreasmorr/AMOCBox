"""
    amoc3box_finite_horizon_resilience.jl

Repeat the 3-box resilience sweep with a finite convergence cutoff and export
the cutoff-dependent measures for the synthesis figure.

The sweep reuses the attractors of the cached CO₂ continuation and samples the
same seeded initial conditions as amoc3box_co2_continuation.jl (shared settings
in src/resilience_sweep.jl). The only difference to the paper's 100 000-year
results is the cutoff (default FINITE_HORIZON_YEARS = 5000 years, the analysis
horizon of the Boussinesq and CLIMBER-X experiments): an initial condition
counts as converged to the on state only if it enters the ε = 0.05 g/kg
neighbourhood of the on state within the cutoff. Hence

  - basin_stability: fraction of initial conditions converged to the on state
    within the cutoff,
  - mean_convergence_time: mean time to that entry over these initial conditions
    (converted from the Attractors.jl normalisation by paper_measure_curve),
  - minimal_critical_shock_magnitude: distance from the on state to the nearest
    initial condition not converged to it within the cutoff (including those
    not converged to any attractor).

Local resilience does not depend on the cutoff and is not exported here.

Run from the AMOCBox directory after amoc3box_co2_continuation.jl:
    julia --project scripts/amoc3box_finite_horizon_resilience.jl [cutoff_years]

Writes data/exports/attractors-2.0.5/resilience_vs_co2_boxmodel_T<cutoff_years>.csv
and caches the measures under data/co2_continuation_finite_horizon/attractors-2.0.5/.
AMOCBOX_CACHE_SOURCE=paper-v1 only loads existing legacy caches and writes review
exports to data/exports/paper-v1. Canonical data/paper files are never replaced here.
"""

using DrWatson
@quickactivate "AMOCResilience"

include(srcdir("used_dynamical_systems.jl"))
include(srcdir("attractor_centered_stability.jl"))
include(srcdir("co2_continuation_config.jl"))
include(srcdir("resilience_sweep.jl"))
include(srcdir("experiment_io.jl"))

using DynamicalSystems
using Attractors
using Statistics
using CSV, DataFrames

"""Run or export one finite-cutoff stage without consuming the caller's CLI arguments."""
function run_finite_horizon_resilience(cutoff_years::Int = FINITE_HORIZON_YEARS)
    cutoff_years > 0 || throw(ArgumentError("The convergence cutoff must be positive."))
    pcurve       = make_co2_pcurve(amoc_params_1xco2, amoc_params_2xco2, T_VALUES)
    n_steps      = length(T_VALUES)

    ds, _, proximity = amoc3box_1xco2()

    # ── Attractors from the cached continuation (never recomputed here) ───────────
    continuation, _ = load_experiment_cache("co2_continuation", continuation_config())
    attractors_cont = continuation["attractors_cont"]
    on_id   = find_on_id(attractors_cont, copy(amoc_params_1xco2))
    last_on = last_on_step(attractors_cont, on_id)

    # ── Sweep with the finite cutoff (cached by cutoff and continuation settings) ─
    sweep_config = delete!(continuation_config(), "consecutive_lost_steps")
    sweep_config["cutoff_years"] = cutoff_years

    sweep, _ = experiment_cache("co2_continuation_finite_horizon", sweep_config) do _
        @info "Resilience sweep with a $(cutoff_years)-year convergence cutoff..."
        nls_measures = resilience_sweep(ds, attractors_cont, pcurve, on_id, proximity.ε;
                                        cutoff_years = cutoff_years,
                                        show_progress = get(ENV, "AMOCBOX_SHOW_PROGRESS", "true") != "false")
        @strdict nls_measures
    end
    nls_measures = sweep["nls_measures"]

    # ── Export for the synthesis figure ───────────────────────────────────────────
    FINITE_HORIZON_MEASURES = [
        "mean_convergence_time",
        "basin_stability",
        "minimal_critical_shock_magnitude",
    ]

    rows = DataFrame(
        co2_ppm   = Float64[],
        t_param   = Float64[],
        measure   = String[],
        value     = Float64[],
        attractor = String[],
    )
    for mname in FINITE_HORIZON_MEASURES
        cv = paper_measure_curve(nls_measures, mname, on_id, n_steps)   # see src/resilience_sweep.jl
        for (i, co2) in enumerate(CO2_VALUES)
            if !isnan(cv[i]) && i <= last_on
                push!(rows, (co2, T_VALUES[i], mname, cv[i], "on"))
            end
        end
    end

    csv_path = joinpath(experiment_output_directory(), "resilience_vs_co2_boxmodel_T$(cutoff_years).csv")
    mkpath(experiment_output_directory())
    CSV.write(csv_path, rows)
    @info "Finite-cutoff resilience CSV saved to: $csv_path"

    bs = measure_curve(nls_measures, "basin_stability", on_id, n_steps)
    println("\nOn-state basin stability with a $(cutoff_years)-year cutoff:")
    for i in findall(!isnan, bs)
        i <= last_on && println("  $(round(CO2_VALUES[i]; digits = 1)) ppm: $(round(bs[i]; digits = 3))")
    end
    return csv_path
end

if abspath(PROGRAM_FILE) == @__FILE__
    cutoff = isempty(ARGS) ? FINITE_HORIZON_YEARS : parse(Int, only(ARGS))
    run_finite_horizon_resilience(cutoff)
end
