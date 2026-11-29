"""
    resilience_sweep.jl

Shared pieces of the 3-box resilience analysis, used by

    scripts/amoc3box_co2_continuation.jl          (100 000-year convergence cutoff)
    scripts/amoc3box_finite_horizon_resilience.jl (finite cutoff, default 5000 years)

`resilience_sweep` fixes every setting of the attractor-centred sweep except the
convergence cutoff, so both scripts sample the same seeded initial conditions
around the same continuation attractors and differ only in how long an initial
condition may take to reach the ε-neighbourhood of an attractor. An initial
condition that has not arrived within the cutoff is labelled -1 by
`BasinMapProximity`: it then counts as outside the on-state basin (basin
stability, minimal critical shock) and is excluded from the mean convergence time.

Include after used_dynamical_systems.jl, attractor_centered_stability.jl and
co2_continuation_config.jl.
"""

"""
    make_co2_pcurve(p1x, p2x, t_values) → Vector{Dict{Int,Float64}}

Return a parameter curve for `global_continuation`.  Each element is a dictionary of
`(index => value)` pairs covering every parameter that differs between `p1x`
and `p2x`.  At step t the parameter vector is:

    params(t) = p1x + t * (p2x - p1x)
"""
function make_co2_pcurve(p1x, p2x, t_values)
    # Which parameter indices actually change?
    changing = findall(i -> p1x[i] != p2x[i], eachindex(p1x))

    pcurve = Vector{Dict{Int,Float64}}(undef, length(t_values))
    for (k, t) in enumerate(t_values)
        p_t = p1x .+ t .* (p2x .- p1x)
        pcurve[k] = Dict(i => p_t[i] for i in changing)
    end
    return pcurve
end

"""
    find_on_id(attractors_cont, params_base) → Int

AMOC-on attractor ID: the attractor with the highest overturning strength at
the first continuation step where any attractor is present.
"""
function find_on_id(attractors_cont, params_base)
    for atts in attractors_cont
        isempty(atts) && continue
        id_q = [(id, amoc_strength(vec(mean(Matrix(att); dims = 1)), params_base))
                for (id, att) in atts if !isempty(att)]
        isempty(id_q) && continue
        return id_q[argmax(last.(id_q))][1]
    end
    return 1  # fallback
end

"""
    last_on_step(attractors_cont, on_id) → Int

Last continuation step at which the on-state attractor is still present.
"""
last_on_step(attractors_cont, on_id) = something(
    findlast(i -> haskey(attractors_cont[i], on_id) && !isempty(attractors_cont[i][on_id]),
             eachindex(attractors_cont)),
    length(attractors_cont),
)

"""
    measure_curve(nls_measures, measure_name, attractor_id, n_steps) → Vector{Float64}

One resilience measure of one attractor along the continuation (NaN where absent).
"""
function measure_curve(nls_measures, measure_name, attractor_id, n_steps)
    out = fill(NaN, n_steps)
    !haskey(nls_measures, measure_name) && return out
    per_step = nls_measures[measure_name]
    for (i, d) in enumerate(per_step)
        i > n_steps && break
        haskey(d, attractor_id) && (out[i] = d[attractor_id])
    end
    return out
end

"""
    paper_measure_curve(nls_measures, measure_name, attractor_id, n_steps) → Vector{Float64}

`measure_curve`, except that `mean_convergence_time` is returned as the mean over
the initial conditions that converge to `attractor_id`, the convergence time
defined in the paper.

Attractors.jl (checked for v1.36; unchanged in v2.0) accumulates `w * t / N` over
the initial conditions of a basin and divides by the total weight of *all*
samples, so its `mean_convergence_time` is the basin fraction times the mean
over the converged initial conditions. With the uniform weighting used here
(`EverywhereUniform`, all weights 1), dividing by `basin_stability` (= N_on / N)
recovers that mean exactly.
"""
function paper_measure_curve(nls_measures, measure_name, attractor_id, n_steps)
    measure_name == "mean_convergence_time" || return measure_curve(
        nls_measures, measure_name, attractor_id, n_steps)
    total    = measure_curve(nls_measures, "mean_convergence_time", attractor_id, n_steps)
    fraction = measure_curve(nls_measures, "basin_stability", attractor_id, n_steps)
    return [f > 0 ? t / f : NaN for (t, f) in zip(total, fraction)]
end

"""
    resilience_sweep(ds, attractors_cont, pcurve, on_id, ε; cutoff_years)

Attractor-centred stability measures along the continuation: `RESILIENCE_SAMPLES`
initial conditions per step from a ±2 g/kg box (±0.2 model units) around the
on-state, step `i` seeded with `SEED + i`. Trajectories are checked against the
continuation attractors every Δt = 1 year, so an initial condition converges if
it enters an ε-neighbourhood within `cutoff_years` (`consecutive_lost_steps`).
"""
function resilience_sweep(ds, attractors_cont, pcurve, on_id, ε;
        cutoff_years::Int, show_progress::Bool = true)
    proximity_options = (;
        Ttr                    = 0.0,
        Δt                     = 1.0,
        stop_at_Δt             = true,
        horizon_limit          = 1e2,
        consecutive_lost_steps = cutoff_years,   # steps of Δt = 1 year
    )
    return stability_measures_attractor_centered(
        ds, attractors_cont, pcurve, on_id;
        grid_delta               = 0.2,   # ±2 g/kg in model units
        grid_step                = 0.02,  # same resolution as the global grid
        ε                        = ε,
        weighting_distribution   = Attractors.EverywhereUniform(),
        finite_time              = FINITE_TIME,
        distance                 = StrictlyMinimumDistance(),
        samples_per_parameter    = RESILIENCE_SAMPLES,
        proximity_mapper_options = proximity_options,
        seed                     = SEED,   # step i uses SEED + i
        show_progress            = show_progress,
    )
end
