using LinearAlgebra

# Analytic systems distinguish a decaying focus from persistent periodic motion.
focus_rule(u, p, t) = SVector(p[1] * u[1] - p[2] * u[2], p[2] * u[1] + p[1] * u[2])
function hopf_rule(u, p, t)
    radial = p[1] - sum(abs2, u)
    return SVector(radial * u[1] - u[2], u[1] + radial * u[2])
end
function bistable_cycle_rule(u, p, t)
    r2 = sum(abs2, u)
    a2, b2 = p[1]^2, p[2]^2
    radial = -0.01 * (r2 - a2) * (r2 - b2) / (a2 * b2)
    return SVector(radial * u[1] - u[2], u[1] + radial * u[2])
end
double_well_rule(u, p, t) = SVector(u[1] - u[1]^3, -u[2])
line_equilibria_rule(u, p, t) = SVector(zero(u[1]), -u[2])
constant_drift_rule(u, p, t) = SVector(one(u[1]), zero(u[2]))

function refinement_system(rule, parameters = Float64[])
    return CoupledODEs(rule, SVector(0.01, 0.01), parameters;
        diffeq = (alg = Rosenbrock23(), abstol = 1e-10, reltol = 1e-10))
end

function circular_cloud(radius, n = 8)
    return StateSpaceSet([SVector(radius * cos(2π * i / n), radius * sin(2π * i / n))
        for i in 0:(n - 1)])
end

@testset "Automatic fixed-point refinement" begin
    @testset "Search settings are part of the new cache identity" begin
        current = continuation_config()
        legacy = continuation_config(legacy = true)
        signature = attractor_search_signature()
        @test length(current) == length(legacy) + 1
        @test all(current[key] == value for (key, value) in legacy)
        @test signature in values(current)
        @test signature != attractor_search_signature(;
            recurrence = merge(recurrence_options(), (; consecutive_attractor_steps = 2000)))
        @test signature != attractor_search_signature(;
            refinement = merge(attractor_refinement_options(), (; trajectory_tolerance = 2e-6)))
        @test refinement_settings(AttractorRefinementOptions()) ==
            Dict(string(key) => value for (key, value) in pairs(attractor_refinement_options()))
    end

    @testset "A damped focus becomes one verified point" begin
        ds = refinement_system(focus_rule, [-1.0, 2.0])
        raw = StateSpaceSet([SVector(0.001, 0.002), SVector(-0.0015, 0.0003),
            SVector(-0.0002, -0.001)])
        before = copy(Matrix(raw))
        step!(ds, 0.5)
        before_state, before_parameters, before_time =
            copy(current_state(ds)), copy(current_parameters(ds)), current_time(ds)
        refined, audit = refine_attractor(ds, raw)
        @test audit["accepted"]
        @test length(refined) == 1
        @test norm(only(refined)) <= 1e-10
        @test norm(focus_rule(only(refined), current_parameters(ds), 0.0)) <= 1e-12
        @test Matrix(raw) == before
        @test current_state(ds) == before_state
        @test current_parameters(ds) == before_parameters
        @test current_time(ds) == before_time

        rejected, branch_audit = refine_attractor(ds, raw;
            branch_check = (root, raw_attractor, parameters) -> false)
        @test !branch_audit["accepted"]
        @test branch_audit["reason"] == "branch_identity_changed"
        @test Matrix(rejected) == before
    end

    @testset "An unstable Hopf centre is not an attractor" begin
        ds = refinement_system(hopf_rule, [0.01])
        raw = circular_cloud(1e-4)
        before = copy(Matrix(raw))
        refined, audit = refine_attractor(ds, raw)
        @test !audit["accepted"]
        @test audit["reason"] == "not_strictly_stable"
        @test Matrix(refined) == before
        @test Matrix(raw) == before
    end

    @testset "A genuine stable cycle stays a point set" begin
        ds = refinement_system(hopf_rule, [1e-4])
        raw = circular_cloud(0.01)
        before = copy(Matrix(raw))
        refined, audit = refine_attractor(ds, raw)
        @test !audit["accepted"]
        @test Matrix(refined) == before
    end

    @testset "A stable centre inside a stable cycle is not sufficient" begin
        # Here r=0 is stable, r=0.0005 is an unstable cycle, and r=0.001
        # is a stable cycle. Its centroid is exactly the stable equilibrium.
        # Only trajectory validation prevents a false collapse of this cloud.
        ds = refinement_system(bistable_cycle_rule, [0.0005, 0.001])
        raw = circular_cloud(0.001)
        before = copy(Matrix(raw))
        refined, audit = refine_attractor(ds, raw)
        @test !audit["accepted"]
        @test audit["reason"] == "trajectory_not_converged"
        @test any(!check["passed"] for check in audit["trajectory_checks"])
        @test Matrix(refined) == before
        @test Matrix(raw) == before
    end

    @testset "Ambiguous roots and exhausted verification preserve the data" begin
        raw = StateSpaceSet([SVector(0.001, 0.002), SVector(0.002, -0.001)])
        before = copy(Matrix(raw))
        for rule in (line_equilibria_rule, constant_drift_rule)
            refined, audit = refine_attractor(refinement_system(rule), raw)
            @test !audit["accepted"]
            @test Matrix(refined) == before
        end
        short_budget = AttractorRefinementOptions(max_verification_time = 0.01)
        refined, audit = refine_attractor(refinement_system(focus_rule, [-1.0, 2.0]), raw;
            options = short_budget)
        @test !audit["accepted"]
        @test Matrix(refined) == before
        @test Matrix(raw) == before
    end

    @testset "Distinct equilibria retain their attractor IDs" begin
        ds = refinement_system(double_well_rule, [0.0])
        raw = [Dict(
            2 => StateSpaceSet([SVector(-1.001, 0.001), SVector(-0.999, -0.001)]),
            7 => StateSpaceSet([SVector(1.001, 0.001), SVector(0.999, -0.001)]),
        )]
        before = Dict(id => copy(Matrix(A)) for (id, A) in only(raw))
        before_state, before_parameters, before_time =
            copy(current_state(ds)), copy(current_parameters(ds)), current_time(ds)
        refined, audit = refine_continuation_attractors(ds, raw, [[1 => 0.0]])
        @test Set(keys(only(refined))) == Set([2, 7])
        @test length(only(refined)[2]) == length(only(refined)[7]) == 1
        @test only(only(refined)[2]) ≈ SVector(-1.0, 0.0) atol = 1e-10
        @test only(only(refined)[7]) ≈ SVector(1.0, 0.0) atol = 1e-10
        @test all(record["accepted"] for record in audit)
        @test all(Matrix(A) == before[id] for (id, A) in only(raw))
        @test current_state(ds) == before_state
        @test current_parameters(ds) == before_parameters
        @test current_time(ds) == before_time
    end

    @testset "Ambiguous tracked IDs are not collapsed onto a shared root" begin
        ds = refinement_system(focus_rule, [-1.0, 2.0])
        raw = [Dict(
            2 => StateSpaceSet([SVector(-0.001, 0.001), SVector(-0.002, -0.001)]),
            7 => StateSpaceSet([SVector(0.001, 0.001), SVector(0.002, -0.001)]),
        )]
        before = Dict(id => copy(Matrix(A)) for (id, A) in only(raw))
        refined, audit = refine_continuation_attractors(ds, raw, [[1 => -1.0]])
        @test Set(keys(only(refined))) == Set([2, 7])
        @test all(!record["accepted"] && record["reason"] == "ambiguous_shared_root"
            for record in audit)
        @test all(Matrix(A) == before[id] for (id, A) in only(refined))
        @test all(Matrix(A) == before[id] for (id, A) in only(raw))
    end

    @testset "AMOC roots near Hopf are refined and remain stable" begin
        cache_path = joinpath(TEST_ROOT, "data", "co2_continuation",
            savename(continuation_config(legacy = true), "jld2"))
        data = JLD2.load(cache_path)
        attractors = data["attractors_cont"]
        on_id = find_on_id(attractors, copy(amoc_params_1xco2))
        pcurve = make_co2_pcurve(amoc_params_1xco2, amoc_params_2xco2, T_VALUES)
        # Independently solved reference roots, checked against the model rule.
        expected = Dict(
            903.0 => SVector(0.32471344335823865, 0.9029962780249765),
            905.8 => SVector(0.3427156841961488, 0.9513216607931833),
            906.64 => SVector(0.34856187464595495, 0.9670060854000965),
        )
        for ppm in (903.0, 905.8, 906.64)
            @testset "$ppm ppm" begin
                index = only(findall(c -> isapprox(c, ppm; atol = 1e-9), CO2_VALUES))
                ds, _, _ = amoc3box_1xco2()
                set_parameters!(ds, pcurve[index])
                raw = attractors[index][on_id]
                before = copy(Matrix(raw))
                refined, audit = refine_attractor(ds, raw)
                @test audit["accepted"]
                @test length(refined) == 1
                fixed_point = only(refined)
                @test fixed_point ≈ expected[ppm] atol = 1e-9
                @test norm(amoc_rule(fixed_point, current_parameters(ds), 0.0)) <= 1e-12
                eigenvalues = eigvals(Matrix(jacobian(ds)(fixed_point, current_parameters(ds), 0.0)))
                @test maximum(real.(eigenvalues)) < 0
                @test amoc_strength(fixed_point, current_parameters(ds)) > 0
                @test Matrix(raw) == before
            end
        end
    end
end
