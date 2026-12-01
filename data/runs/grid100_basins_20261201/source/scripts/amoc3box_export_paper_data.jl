"""
    amoc3box_export_paper_data.jl

Export basin-of-attraction data, attractor positions, and representative
trajectories for the 3-box AMOC model to CSV files consumed by plotting_paper.py.

Loops over every t step that was computed in the CO₂ continuation and exports
one set of CSVs per step, tagged by the rounded CO₂ value:

    data/exports/attractors-2.0.5/basin_{co2}ppm.csv         — 100×100 basin label grid
    data/exports/attractors-2.0.5/trajectories_{co2}ppm.csv  — traj_id, time, S_N, S_T, q
    data/exports/attractors-2.0.5/attractors_{co2}ppm.csv    — state, S_N, S_T, q

Canonical data/paper files are never replaced. This script uses Attractors 2.0.5.

Attractor locations are taken directly from the continuation cache (no fresh
attractor search per step).  Basin grids and trajectories are computed fresh.
The basin grid is the 100×100 resilience grid around the on-state, classified with
the same proximity threshold (0.05 g/kg) and 100,000-year cutoff as the resilience
sweep, so it reproduces the labels behind basin volume and minimal critical shock.

Must be run after amoc3box_co2_continuation.jl has produced the JLD2 cache.

Run from the project root:
    julia --project scripts/amoc3box_export_paper_data.jl
"""

using DrWatson
@quickactivate "AMOCResilience"

include(srcdir("used_dynamical_systems.jl"))
include(srcdir("co2_continuation_config.jl"))
include(srcdir("experiment_io.jl"))

using DynamicalSystems
using Attractors
using Statistics
using CSV
using DataFrames

# Continuation parameters (T_VALUES, CO2_VALUES, continuation_config) come from
# src/co2_continuation_config.jl, shared with amoc3box_co2_continuation.jl, so
# that produce_or_load finds the same JLD2 cache file.

# ─────────────────────────────────────────────────────────────────────────────
# Settings
# ─────────────────────────────────────────────────────────────────────────────

const T_MAX      = 3000.0   # integration length for trajectories
const DT_TRAJ    = 1.0      # output time step
const GRID_RES    = RESILIENCE_GRID_RESOLUTION   # basin grid resolution (100×100)
const BASIN_DELTA = RESILIENCE_GRID_DELTA        # half-width of the grid (±2 g/kg)
const BASIN_EPSILON = amoc3box_1xco2()[3].ε      # resilience threshold, 0.05 g/kg

# ─────────────────────────────────────────────────────────────────────────────
# Helper: AMOC overturning strength in Sv
# ─────────────────────────────────────────────────────────────────────────────

sv(q_m3s) = q_m3s / 1e6

# ─────────────────────────────────────────────────────────────────────────────
# Helper: integrate ds from u0 for T_MAX years
# ─────────────────────────────────────────────────────────────────────────────

function integrate_trajectory(ds, u0, params, T_max, dt)
    reinit!(ds, u0)
    traj, tvec = DynamicalSystems.trajectory(ds, T_max; Δt = dt)
    n = length(tvec)
    S_N_arr = [traj[i][1] for i in 1:n]
    S_T_arr = [traj[i][2] for i in 1:n]
    q_arr   = [sv(amoc_strength([S_N_arr[i], S_T_arr[i]], params)) for i in 1:n]
    return tvec, S_N_arr, S_T_arr, q_arr
end

# ─────────────────────────────────────────────────────────────────────────────
# Helper: identify on-attractor ID (highest q)
# ─────────────────────────────────────────────────────────────────────────────

function find_on_id(attractors_dict, params)
    id_q = [(id, sv(amoc_strength(vec(mean(Matrix(att); dims = 1)), params)))
            for (id, att) in attractors_dict if !isempty(att)]
    isempty(id_q) && return nothing
    return id_q[argmax(last.(id_q))][1]
end

# ─────────────────────────────────────────────────────────────────────────────
# Process one t step
# ─────────────────────────────────────────────────────────────────────────────

function process_step(i, t_val, co2_val, attractors_from_cont)
    tag = "$(round(Int, co2_val))ppm"
    @info "Processing t=$(round(t_val; digits=2))  CO₂=$(round(co2_val; digits=0)) ppm  →  $tag"

    params = amoc_params_1xco2 .+ t_val .* (amoc_params_2xco2 .- amoc_params_1xco2)
    ds, _, _ = amoc3box_at_t(t_val)

    # ── Identify on- and off-attractors ──────────────────────────────────────
    on_id  = find_on_id(attractors_from_cont, params)
    if isnothing(on_id)
        @warn "  No valid attractor found at step $i (t=$t_val) — skipping."
        return
    end

    id_q_pairs = [
        (id, sv(amoc_strength(vec(mean(Matrix(att); dims = 1)), params)))
        for (id, att) in attractors_from_cont if !isempty(att)
    ]
    sort!(id_q_pairs; by = last, rev = true)
    off_id = length(id_q_pairs) >= 2 ? id_q_pairs[2][1] : on_id

    att_on_state  = vec(mean(Matrix(attractors_from_cont[on_id]);  dims = 1))
    att_off_state = (on_id != off_id) ?
                    vec(mean(Matrix(attractors_from_cont[off_id]); dims = 1)) :
                    att_on_state .+ [0.5, -0.5]  # fallback: monostable step

    q_on  = sv(amoc_strength(att_on_state,  params))
    q_off = sv(amoc_strength(att_off_state, params))

    # ── Export attractor positions ────────────────────────────────────────────
    attr_df = DataFrame(
        state = ["on",            "off"           ],
        S_N   = [att_on_state[1], att_off_state[1]],
        S_T   = [att_on_state[2], att_off_state[2]],
        q     = [q_on,            q_off           ],
    )
    attr_path = joinpath(experiment_output_directory(), "attractors_$(tag).csv")
    CSV.write(attr_path, attr_df)
    @info "  Attractor CSV saved: $attr_path"

    # ── Basin grid: the resilience grid around the on-attractor ──────────────
    # Same initial conditions (attractor_centered_grid), parameters, attractors
    # and mapper settings as resilience_sweep, hence the same labels.
    sn_c, st_c = att_on_state[1], att_on_state[2]
    xg = range(sn_c - BASIN_DELTA, sn_c + BASIN_DELTA; length = GRID_RES)
    yg = range(st_c - BASIN_DELTA, st_c + BASIN_DELTA; length = GRID_RES)

    prox_mapper = BasinMapProximity(ds, attractors_from_cont;
        ε = BASIN_EPSILON,
        resilience_proximity_options(CONSECUTIVE_LOST_STEPS)...,   # see src/co2_continuation_config.jl
    )
    boa = basins_of_attraction(prox_mapper, (xg, yg); show_progress = false)
    basins = extract_basins(boa)

    basin_rows = DataFrame(S_N = Float64[], S_T = Float64[], basin_label = Int[])
    for (ix, sn) in enumerate(xg), (iy, st) in enumerate(yg)
        push!(basin_rows, (sn, st, basins[ix, iy]))
    end
    basin_path = joinpath(experiment_output_directory(), "basin_$(tag).csv")
    CSV.write(basin_path, basin_rows)
    @info "  Basin CSV saved: $basin_path (centred on on-attractor, ±$(BASIN_DELTA) model units)"

    # ── Trajectories from the paper perturbations ────────────────────────────
    # (ΔS_N, ΔS_T) = (∓1.6, +1.6), (−1.6, −1.6), (+1.6, −1.8) g/kg around the
    # on attractor; BOX_PERTURBATIONS_PSU in amoc_plot_style.py, which
    # plotting_paper.py checks. The Boussinesq and CLIMBER-X figures use the
    # nearest grid points, with the lower-right one at −2 g/kg instead.
    r = BASIN_DELTA * 0.8   # 1.6 g/kg, slightly inside the grid boundary
    ics = [
        SVector(sn_c - r, st_c + r),                  # upper-left
        SVector(sn_c + r, st_c + r),                  # upper-right
        SVector(sn_c - r, st_c - r),                  # lower-left
        SVector(sn_c + r, st_c - 0.9 * BASIN_DELTA),  # lower-right (−1.8 g/kg)
    ]

    traj_rows = DataFrame(
        traj_id = Int[],
        time    = Float64[],
        S_N     = Float64[],
        S_T     = Float64[],
        q       = Float64[],
    )

    for (tid, ic) in enumerate(ics)
        @info "  Integrating trajectory $tid/4 from $ic ..."
        tvec, SN_arr, ST_arr, q_arr = integrate_trajectory(ds, ic, params, T_MAX, DT_TRAJ)
        for k in 1:length(tvec)
            push!(traj_rows, (tid, tvec[k], SN_arr[k], ST_arr[k], q_arr[k]))
        end
    end

    traj_path = joinpath(experiment_output_directory(), "trajectories_$(tag).csv")
    CSV.write(traj_path, traj_rows)
    @info "  Trajectories CSV saved: $traj_path"

    return nothing
end

# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

function main()
    require_current_attractors()
    mkpath(experiment_output_directory())

    # ── Load continuation results from cache ─────────────────────────────────
    config = continuation_config()

    data, _ = load_experiment_cache("co2_continuation", config)

    attractors_cont = data["attractors_cont"]
    n_steps = length(T_VALUES)

    # Identify on-attractor ID using the 1×CO₂ parameters
    on_id_global = let
        first_nonempty = findfirst(!isempty, attractors_cont)
        isnothing(first_nonempty) && error("No attractors found in continuation.")
        find_on_id(attractors_cont[first_nonempty], copy(amoc_params_1xco2))
    end
    @info "On-attractor ID: $on_id_global"

    # ── Export every step where the on-attractor is present ──────────────────
    n_exported = 0
    for i in 1:n_steps
        atts = attractors_cont[i]
        isempty(atts)                          && continue
        !haskey(atts, on_id_global)            && continue
        isempty(atts[on_id_global])            && continue

        process_step(i, T_VALUES[i], CO2_VALUES[i], atts)
        n_exported += 1
    end

    @info "Done. Exported $n_exported steps to $(experiment_output_directory())"
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
