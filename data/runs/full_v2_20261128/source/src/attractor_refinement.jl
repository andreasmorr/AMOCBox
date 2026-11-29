# Conservative equilibrium verification for autonomous CoupledODEs attractors.
# This is a postprocessing step: recurrence discovery, matching, and seeding
# retain their original behavior. A centroid is only a Newton starting guess.
using DynamicalSystems, Attractors
using LinearAlgebra
using Statistics: mean
using SHA

const ATTRACTOR_REFINEMENT_SOURCE_SHA256 = bytes2hex(sha256(read(@__FILE__)))

Base.@kwdef struct AttractorRefinementOptions
    candidate_max_points::Int = 16
    candidate_max_diameter::Float64 = 0.05
    max_root_distance::Float64 = 0.05
    root_residual_tolerance::Float64 = 1e-12
    root_position_tolerance::Float64 = 1e-10
    root_agreement_tolerance::Float64 = 1e-8
    newton_max_iterations::Int = 40
    newton_max_backtracks::Int = 20
    jacobian_condition_limit::Float64 = 1e12
    stability_margin::Float64 = 1e-10
    trajectory_tolerance::Float64 = 1e-6
    contraction_factor::Float64 = 0.01
    local_probe_radius::Float64 = 1e-5
    minimum_relaxation_times::Float64 = 10.0
    tail_relaxation_times::Float64 = 1.0
    tail_periods::Float64 = 2.0
    samples_per_timescale::Int = 32
    max_verification_time::Float64 = 200_000.0
    verification_abstol::Float64 = 1e-10
    verification_reltol::Float64 = 1e-10
end

refinement_settings(o::AttractorRefinementOptions) =
    Dict(string(k) => getfield(o, k) for k in fieldnames(typeof(o)))

function _validate_refinement_options(o)
    all(v -> isfinite(v) && v > 0, values(refinement_settings(o))) ||
        throw(ArgumentError("All attractor refinement settings must be positive and finite."))
    o.contraction_factor < 1 || throw(ArgumentError("contraction_factor must be below one."))
    return nothing
end

function _refinement_rhs(ds, u, p)
    if isinplace(ds)
        du = similar(u)
        dynamic_rule(ds)(du, u, p, 0.0)
        return du
    end
    return collect(dynamic_rule(ds)(u, p, 0.0))
end

function _refinement_jacobian(ds, jac, u, p)
    if isinplace(ds)
        J = Matrix{Float64}(undef, length(u), length(u))
        jac(J, u, p, 0.0)
        return J
    end
    return Matrix(jac(u, p, 0.0))
end

function _refinement_newton(ds, jac, start, p, center, o)
    u = copy(start)
    for iteration in 1:o.newton_max_iterations
        f = _refinement_rhs(ds, u, p)
        J = _refinement_jacobian(ds, jac, u, p)
        all(isfinite, f) && all(isfinite, J) || return nothing, "nonfinite_root_evaluation"
        cond(J) <= o.jacobian_condition_limit || return nothing, "ill_conditioned_jacobian"
        correction = J \ f
        if norm(f, Inf) <= o.root_residual_tolerance &&
                norm(correction, Inf) <= o.root_position_tolerance
            return (point = u, residual = norm(f, Inf), correction = norm(correction, Inf),
                    iterations = iteration, jacobian = J), "root_converged"
        end
        accepted = false
        α = 1.0
        for _ in 1:o.newton_max_backtracks
            trial = u - α * correction
            if norm(trial - center) <= o.max_root_distance
                trial_f = _refinement_rhs(ds, trial, p)
                if all(isfinite, trial_f) && norm(trial_f) < norm(f)
                    u = trial
                    accepted = true
                    break
                end
            end
            α *= 0.5
        end
        accepted || return nothing, "newton_step_rejected"
    end
    return nothing, "newton_iteration_limit"
end

"""
    refine_attractor(ds, A; options, branch_check=nothing) -> (reference, audit)

For an autonomous `CoupledODEs`, replace a small candidate cloud by a singleton
only after independently converged Newton solves, strict linear stability, and
trajectory confirmation from every stored point and nearby coordinate probes.
The final trajectory window must cover a relaxation time and two linear
oscillation periods, and satisfy both absolute distance and contraction checks.
Cycles and ambiguous, unstable, or unverified candidates retain their raw points.

`branch_check(root, raw_attractor, parameters)` may impose a model-specific
branch identity check. All distances are in model coordinates. The caller's
system and attractor are never mutated. No basin/proximity ε is used or changed.
"""
function refine_attractor(ds, A; options = AttractorRefinementOptions(), branch_check = nothing)
    o = options
    _validate_refinement_options(o)
    audit = Dict{String, Any}(
        "accepted" => false, "reason" => "not_checked", "raw_point_count" => length(A),
        "algorithm" => "verified-fixedpoints-v1", "settings" => refinement_settings(o),
        "source_sha256" => ATTRACTOR_REFINEMENT_SOURCE_SHA256,
    )
    reject(reason) = (audit["reason"] = reason; (deepcopy(A), audit))
    ds isa CoupledODEs || return reject("unsupported_system_type")
    isempty(A) && return reject("empty_attractor")
    length(A) <= o.candidate_max_points || return reject("too_many_points")
    points = [collect(Float64, u) for u in A]
    all(u -> all(isfinite, u), points) || return reject("nonfinite_raw_points")
    center = vec(mean(Matrix(A); dims = 1))
    diameter = maximum(norm(u - v) for u in points for v in points)
    audit["raw_diameter"] = diameter
    diameter <= o.candidate_max_diameter || return reject("cloud_too_large")
    work_ds = deepcopy(ds)
    p = deepcopy(current_parameters(work_ds))
    try
        jac = jacobian(work_ds)
        solutions = []
        for start in unique(vcat([center], points))
            solution, reason = _refinement_newton(work_ds, jac, start, p, center, o)
            isnothing(solution) && return reject(reason)
            push!(solutions, solution)
        end
        root = first(solutions).point
        audit["root"] = root
        audit["root_residual"] = maximum(s.residual for s in solutions)
        audit["root_position_correction"] = maximum(s.correction for s in solutions)
        audit["newton_iterations"] = [s.iterations for s in solutions]
        audit["root_start_agreement"] = maximum(norm(s.point - root) for s in solutions)
        audit["max_raw_root_distance"] = maximum(norm(u - root) for u in points)
        audit["root_start_agreement"] <= o.root_agreement_tolerance || return reject("roots_disagree")
        audit["max_raw_root_distance"] <= o.max_root_distance || return reject("root_too_far")
        if !isnothing(branch_check) && !branch_check(root, A, p)
            return reject("branch_identity_changed")
        end
        eigenvalues = eigvals(first(solutions).jacobian)
        audit["eigenvalues_real"] = real.(eigenvalues)
        audit["eigenvalues_imag"] = imag.(eigenvalues)
        spectral_abscissa = maximum(real.(eigenvalues))
        spectral_abscissa < -o.stability_margin || return reject("not_strictly_stable")
        τ = -1 / spectral_abscissa
        frequencies = filter(ω -> ω > o.stability_margin, abs.(imag.(eigenvalues)))
        period = isempty(frequencies) ? 0.0 : maximum(2π ./ frequencies)
        tail = max(o.tail_relaxation_times * τ, o.tail_periods * period)
        audit["relaxation_time"] = τ
        audit["longest_linear_period"] = period
        audit["terminal_window_duration"] = tail

        starts = copy(points)
        for dimension in eachindex(root), direction in (-1, 1)
            probe = copy(root)
            probe[dimension] += direction * o.local_probe_radius
            push!(starts, probe)
        end
        starts = unique(starts)
        initial_distances = [norm(u - root) for u in starts]
        limits = [min(o.trajectory_tolerance, d * o.contraction_factor) for d in initial_distances]
        # An already exact raw point carries no independent contraction evidence;
        # the coordinate probes still have to pass the full dynamical check.
        checks = findall(d -> d > o.root_position_tolerance, initial_distances)
        decay_times = maximum(log(initial_distances[i] / limits[i]) + 2 for i in checks)
        duration = max(o.minimum_relaxation_times * τ, decay_times * τ + tail)
        audit["verification_duration"] = duration
        duration <= o.max_verification_time || return reject("verification_time_limit")
        sample_dt = min(τ, period > 0 ? period : τ) / o.samples_per_timescale
        verification_ds = CoupledODEs(deepcopy(work_ds), (
            abstol = o.verification_abstol, reltol = o.verification_reltol,
        ))
        checks_report = Dict{String, Any}[]
        audit["trajectory_checks"] = checks_report
        for i in checks
            reinit!(verification_ds, starts[i]; p = deepcopy(p), t0 = 0.0)
            states, _ = trajectory(verification_ds, tail;
                Ttr = duration - tail, Δt = sample_dt)
            distances = [norm(u - root) for u in states]
            max_distance = maximum(distances)
            passed = successful_step(verification_ds) && all(isfinite, distances) && max_distance <= limits[i]
            push!(checks_report, Dict(
                "start" => starts[i], "initial_distance" => initial_distances[i],
                "maximum_terminal_distance" => max_distance,
                "terminal_distance" => last(distances), "required_distance" => limits[i],
                "passed" => passed,
            ))
            passed || return reject("trajectory_not_converged")
        end
        audit["accepted"] = true
        audit["reason"] = "verified_stable_equilibrium"
        return StateSpaceSet([convert(typeof(first(A)), root)]), audit
    catch err
        err isa InterruptException && rethrow()
        audit["error_type"] = string(typeof(err))
        audit["error"] = sprint(showerror, err)
        return reject("verification_error")
    end
end

"""Refine each already-matched attractor, retaining IDs and all raw inputs."""
function refine_continuation_attractors(ds, raw_attractors_cont, pcurve;
        options = AttractorRefinementOptions(), branch_check = nothing)
    length(raw_attractors_cont) == length(pcurve) || throw(DimensionMismatch("Continuation lengths differ."))
    refined = deepcopy(raw_attractors_cont)
    audits = Dict{String, Any}[]
    work_ds = deepcopy(ds)
    for (i, parameters) in enumerate(pcurve)
        set_parameters!(work_ds, parameters)
        step_audits = Dict{Int, Dict{String, Any}}()
        for (id, A) in raw_attractors_cont[i]
            reference, audit = refine_attractor(work_ds, A; options, branch_check)
            audit["step"] = i
            audit["attractor_id"] = id
            audit["parameter_updates"] = deepcopy(parameters)
            refined[i][id] = reference
            step_audits[id] = audit
            push!(audits, audit)
        end
        # Never collapse distinct tracked IDs onto an indistinguishable root.
        accepted_ids = [id for (id, a) in step_audits if a["accepted"]]
        for j in eachindex(accepted_ids), k in (j + 1):length(accepted_ids)
            id1, id2 = accepted_ids[j], accepted_ids[k]
            a1, a2 = step_audits[id1], step_audits[id2]
            if norm(a1["root"] - a2["root"]) <= options.root_agreement_tolerance
                for id in (id1, id2)
                    refined[i][id] = deepcopy(raw_attractors_cont[i][id])
                    step_audits[id]["accepted"] = false
                    step_audits[id]["reason"] = "ambiguous_shared_root"
                end
            end
        end
    end
    return refined, audits
end
