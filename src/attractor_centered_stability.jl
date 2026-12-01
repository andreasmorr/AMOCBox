"""
    attractor_centered_stability.jl

Custom replacement for `Attractors.stability_quantifiers_along_continuation` that
evaluates initial conditions on a regular grid **centred on the on-state attractor**
at each parameter continuation step, rather than on a fixed global grid.

Motivation: the global grid used by `BasinMapRecurrences` to find attractors
covers a large region of state space. For resilience measures we want to evaluate
how robustly the system stays in the on-state when perturbed from near that state.
Using a locally centred grid of ±`grid_delta` (model units) around the on-attractor
makes the sampling physically meaningful and consistent across CO₂ levels, even as
the attractor drifts in state space. The grid is deterministic: every step uses the
same set of perturbations relative to its own on-state, and no random numbers enter
the resilience measures.

Unit convention (3-box AMOC model):
  model unit = 100 × (S − S₀),  S₀ = 0.035 kg/kg (35 g/kg)
  ⟹  1 model unit = 10 g/kg,  0.1 model unit = 1 g/kg
  ⟹  ±2 g/kg  ≡  ±0.2 model units  (default `grid_delta`)
"""

using Statistics: mean
using Attractors: ProgressMeter

"""
    stability_measures_attractor_centered(
        ds, attractors_cont, pcurve, on_id;
        grid_delta, grid_resolution,
        ε, weighting_distribution, finite_time, distance,
        proximity_mapper_options, show_progress
    ) → Dict{String, Vector{Dict{Int,Float64}}}

Compute stability / resilience measures along a parameter continuation curve,
evaluating a regular `grid_resolution × grid_resolution` grid of initial conditions
that spans a square centred on the on-state attractor at each step (see
`attractor_centered_grid`).

# Arguments
- `ds`: the `DynamicalSystem` (parameters are mutated in-place per step).
- `attractors_cont`: vector of attractor dicts from `global_continuation`.
- `pcurve`: vector of parameter-update dictionaries, one per continuation step.
- `on_id`: attractor ID that corresponds to the AMOC-on state (from `find_on_id`).

# Keyword arguments
- `grid_delta = 0.2`: half-width of the sampled square in model units (0.2 ≡ ±2 g/kg).
- `grid_resolution = 100`: grid points per axis, edges included; the step therefore
  evaluates `grid_resolution^2` initial conditions (100 × 100 = 10,000).
- `ε`, `weighting_distribution`, `finite_time`, `distance`: identical semantics to
  `stability_quantifiers_along_continuation` — each may be a scalar, an `AbstractVector`
  (indexed by step), or a `Function(p, attractors)`.
- `proximity_mapper_options`: keyword args forwarded to `BasinMapProximity`.
- `show_progress`: show a ProgressMeter bar.

# Returns
Same format as `stability_quantifiers_along_continuation`:
`Dict` mapping measure name → `Vector{Dict{attractor_id → value}}`.
Steps where the on-attractor is absent return empty inner dicts.
"""
function stability_measures_attractor_centered(
    ds,
    attractors_cont,
    pcurve,
    on_id::Int;
    grid_delta::Float64 = 0.2,
    grid_resolution::Int = 100,
    ε = nothing,
    weighting_distribution = Attractors.EverywhereUniform(),
    finite_time = 1.0,
    distance    = Attractors.StrictlyMinimumDistance(),
    proximity_mapper_options    = NamedTuple(),
    show_progress::Bool = true,
)
    n        = length(pcurve)
    progress = ProgressMeter.Progress(
        n; desc = "Attractor-centred stability measures:", enabled = show_progress,
    )

    measures_cont = []
    measure_names = nothing

    for (i, p) in enumerate(pcurve)
        set_parameters!(ds, p)
        attractors = attractors_cont[i]

        # Skip steps where the on-attractor has disappeared
        if isempty(attractors) || !haskey(attractors, on_id) || isempty(attractors[on_id])
            push!(measures_cont, Dict{String, Dict{Int64, Float64}}())
            ProgressMeter.next!(progress)
            continue
        end

        # ── Centroid of on-state attractor ────────────────────────────────────
        A_on    = attractors[on_id]
        centroid = vec(mean(Matrix(A_on); dims = 1))

        # ── Regular grid over the ±grid_delta square around the on-attractor ──
        sampler = PrescribedICs(attractor_centered_grid(centroid, grid_delta, grid_resolution))

        # ── Per-step parameter dispatch (scalar / vector / function) ─────────
        ε_ = _resolve(ε,                    i, p, attractors)
        wd = _resolve(weighting_distribution, i, p, attractors)
        ft = _resolve(finite_time,            i, p, attractors)
        d  = _resolve(distance,               i, p, attractors)

        # ── Accumulate stability measures ─────────────────────────────────────
        accumulator = StabilityQuantifiersAccumulator(
            BasinMapProximity(ds, attractors; ε = ε_, proximity_mapper_options...);
            weighting_distribution = wd, finite_time = ft, distance = d,
            basin_entropy = false,
        )

        basins_fractions(accumulator, sampler; show_progress = false)
        measures = finalize_paper_accumulator(accumulator)

        if measure_names === nothing
            measure_names = collect(keys(measures))
        end
        push!(measures_cont, measures)
        ProgressMeter.next!(progress)
    end

    # ── Transpose to expected output format ───────────────────────────────────
    transposed = Dict{String, Vector{Dict{Int64, Float64}}}()
    isnothing(measure_names) && return transposed
    for name in measure_names
        transposed[name] = Vector{Dict{Int64, Float64}}()
    end
    for measures in measures_cont
        for name in measure_names
            push!(transposed[name], get(measures, name, Dict{Int64, Float64}()))
        end
    end
    return transposed
end

"""
    attractor_centered_grid(centre, grid_delta, grid_resolution) → Vector{SVector{2,Float64}}

Regular `grid_resolution × grid_resolution` grid of initial conditions spanning the
closed square `centre ± grid_delta`, edges included. Each axis is
`range(c - grid_delta, c + grid_delta; length = grid_resolution)`, the convention of
the exported basin grids, so the spacing is `2grid_delta / (grid_resolution - 1)`.
With an even resolution the centre itself is not a grid point. The vector is ordered
with the first coordinate (`S_N`) varying fastest.
"""
function attractor_centered_grid(centre, grid_delta::Real, grid_resolution::Int)
    length(centre) == 2 || throw(ArgumentError("The attractor-centred grid is two-dimensional."))
    grid_delta > 0 || throw(ArgumentError("The grid half-width must be positive."))
    grid_resolution >= 2 || throw(ArgumentError("The grid needs at least two points per axis."))
    xg = range(centre[1] - grid_delta, centre[1] + grid_delta; length = grid_resolution)
    yg = range(centre[2] - grid_delta, centre[2] + grid_delta; length = grid_resolution)
    return vec([SVector{2, Float64}(x, y) for x in xg, y in yg])
end

"""
Uniform continuous box sampler with an explicit Xoshiro seed and draw order.
Used for the random initial conditions of the global continuation (attractor
discovery); the resilience measures use `attractor_centered_grid` instead.
"""
function seeded_box_sampler(grid, seed::Union{Int, Nothing})
    sampler, = isnothing(seed) ? statespace_sampler(grid) : statespace_sampler(grid, seed)
    return sampler
end

"""
Finalize metrics for all known attractors, including zero-return basins.

Attractors 2.0.5 restricts nonlocal dictionaries to observed labels. A known
attractor receiving no returns still has zero basin fraction and a finite
minimum critical shock; it must not disappear from the exported curve.
No synthetic ICs are added and no trajectories are re-integrated.
"""
function finalize_paper_accumulator(accumulator::StabilityQuantifiersAccumulator)
    measures = finalize_accumulator(accumulator)
    attractors = extract_attractors(accumulator)
    missing_ids = setdiff(vcat(collect(keys(attractors)), -1), unique(accumulator.bs))
    zero_measures = (
        "basin_fraction", "basin_stability", "finite_time_basin_stability",
        "mean_convergence_time", "mean_convergence_pace", "maximal_convergence_time",
        "maximal_convergence_pace", "mean_noncritical_shock_magnitude",
        "maximal_noncritical_shock_magnitude",
    )
    nan_measures = (
        "median_convergence_time", "median_convergence_pace", "characteristic_return_time",
        "reactivity", "maximal_amplification", "maximal_amplification_time",
    )
    for id in missing_ids
        for name in zero_measures
            # Failed trajectories have zero fraction but undefined convergence/shock metrics.
            measures[name][id] = id == -1 && !(name in zero_measures[1:3]) ? NaN : 0.0
        end
        for name in nan_measures
            get!(measures[name], id, NaN) # native finalizer already computes local fixed-point metrics
        end
        measures["minimal_critical_shock_magnitude"][id] = id == -1 ? NaN : minimum((
            Attractors.set_distance(StateSpaceSet([u]), attractors[id], accumulator.distance)
            for u in accumulator.u0s if Attractors.pdf(accumulator.weighting_distribution, u) > 0
        ); init = Inf)
    end
    return measures
end

# ─── Internal helper ─────────────────────────────────────────────────────────

"""Resolve a per-step parameter that may be a scalar, vector, or function."""
function _resolve(x, i::Int, p, attractors)
    x isa AbstractVector && return x[i]
    x isa Function       && return x(p, attractors)
    return x
end
