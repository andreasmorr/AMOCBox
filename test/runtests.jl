# Run from AMOCBox with: julia --project=. --startup-file=no test/runtests.jl
# These checks never write experiment caches, exports, or figures.
using Test, Random, Statistics
using DrWatson, JLD2, Attractors, DynamicalSystems

const TEST_ROOT = normpath(joinpath(@__DIR__, ".."))
include(joinpath(TEST_ROOT, "src", "used_dynamical_systems.jl"))
include(joinpath(TEST_ROOT, "src", "attractor_refinement.jl"))
include(joinpath(TEST_ROOT, "src", "attractor_centered_stability.jl"))
include(joinpath(TEST_ROOT, "src", "co2_continuation_config.jl"))
include(joinpath(TEST_ROOT, "src", "resilience_sweep.jl"))
include(joinpath(TEST_ROOT, "src", "attractors_v2_compat.jl"))
include(joinpath(TEST_ROOT, "src", "experiment_io.jl"))

contraction_rule(u, p, t) = p[1] * u
contraction_system() = DeterministicIteratedMap(contraction_rule, SVector(1.0, 0.0), [0.5])
origin_attractor() = Dict(1 => StateSpaceSet([SVector(0.0, 0.0)]))
function contraction_mapper(cutoff)
    return BasinMapProximity(contraction_system(), origin_attractor();
        ε = 0.2, Δt = 1, Ttr = 0, consecutive_lost_steps = cutoff)
end

@testset "Attractors 2.0.5 migration" begin
    @test pkgversion(Attractors) == v"2.0.5"

    @testset "Version-separated caches and read-only legacy access" begin
        missing_config = Dict("migration_test_missing_cache" => true)
        withenv("AMOCBOX_CACHE_SOURCE" => nothing) do
            @test selected_cache_source() == "attractors-2.0.5"
            @test experiment_cache_directory("co2_continuation") ==
                joinpath(TEST_ROOT, "data", "co2_continuation", "attractors-2.0.5")
            @test experiment_output_directory() ==
                joinpath(TEST_ROOT, "data", "exports", "attractors-2.0.5")
            @test_throws ErrorException load_experiment_cache("co2_continuation", missing_config)
        end
        withenv("AMOCBOX_CACHE_SOURCE" => "paper-v1") do
            @test experiment_cache_directory("co2_continuation") ==
                joinpath(TEST_ROOT, "data", "co2_continuation")
            @test experiment_output_directory() == joinpath(TEST_ROOT, "data", "exports", "paper-v1")
            computed = Ref(false)
            @test_throws ErrorException experiment_cache(
                () -> (computed[] = true), "co2_continuation", missing_config)
            @test !computed[]
            @test_throws ErrorException require_fresh_export_source()
        end
        withenv("AMOCBOX_CACHE_SOURCE" => "invalid") do
            @test_throws ArgumentError selected_cache_source()
        end
        @test_throws ArgumentError experiment_cache_directory("invalid")
    end

    @testset "Legacy seeded initial-condition sequence" begin
        grid = (range(-0.3, 0.1; step = 0.02), range(0.7, 1.1; step = 0.02))
        sampler = seeded_box_sampler(grid, SEED + 48)
        rng = Xoshiro(SEED + 48)
        mins = collect(first.(grid))
        widths = collect(last.(grid)) .- mins
        expected = zeros(2)
        for _ in 1:16
            rand!(rng, expected)
            expected .*= widths
            expected .+= mins
            @test sampler() == expected
        end
    end

    @testset "Cutoff and conditional mean semantics" begin
        # 1 -> 0.5 -> 0.25 -> 0.125 first enters ε = 0.2 at step 3.
        too_short = contraction_mapper(2)
        inclusive = contraction_mapper(3)
        @test too_short(SVector(1.0, 0.0)) == -1
        @test isinf(convergence_time(too_short))
        @test inclusive(SVector(1.0, 0.0)) == 1
        @test convergence_time(inclusive) == 3

        accumulator = StabilityQuantifiersAccumulator(contraction_mapper(3);
            finite_time = 2, distance = StrictlyMinimumDistance(), idistances = [])
        points = [SVector(1.0, 0.0), SVector(0.5, 0.0), SVector(4.0, 0.0)]
        fractions = basins_fractions(accumulator, PrescribedICs(points); show_progress = false)
        measures = finalize_accumulator(accumulator)
        @test fractions isa AbstractDict
        @test measures isa AbstractDict
        @test fractions[1] ≈ 2 / 3
        @test measures["basin_stability"][1] ≈ 2 / 3
        @test measures["finite_time_basin_stability"][1] ≈ 1 / 3
        @test measures["mean_convergence_time"][1] ≈ 5 / 3
        # The non-returning point must contribute to the critical shock.
        @test measures["minimal_critical_shock_magnitude"][1] == 4.0
        continuation = Dict(k => [v] for (k, v) in measures)
        @test only(paper_measure_curve(continuation, "mean_convergence_time", 1, 1)) ≈ 2.5

        # Attractors 2 may omit a supplied attractor if no IC reaches it.
        # Paper exports must retain a zero basin and finite critical shock.
        no_returns = StabilityQuantifiersAccumulator(contraction_mapper(1);
            distance = StrictlyMinimumDistance(), idistances = [])
        basins_fractions(no_returns, PrescribedICs([SVector(1.0, 0.0), SVector(2.0, 0.0)]);
            show_progress = false)
        empty_measures = finalize_paper_accumulator(no_returns)
        @test empty_measures["basin_stability"][1] == 0.0
        @test empty_measures["minimal_critical_shock_magnitude"][1] == 1.0
        @test empty_measures["characteristic_return_time"][1] ≈ 1 / abs(log(0.5))
        @test isnan(only(paper_measure_curve(
            Dict(k => [v] for (k, v) in empty_measures), "mean_convergence_time", 1, 1)))
    end

    @testset "Global continuation with v2 sampler and result" begin
        grid = (range(-1.0, 1.0; length = 21), range(-1.0, 1.0; length = 21))
        mapper = BasinMapRecurrences(contraction_system(), grid;
            Δt = 1, consecutive_recurrences = 10,
            consecutive_attractor_steps = 10, consecutive_basin_steps = 10,
            consecutive_lost_steps = 100)
        algorithm = AttractorSeedContinueMatch(mapper)
        sampler = RandomICsSampler(seeded_box_sampler(grid, SEED), 8)
        output = amoc_global_continuation(algorithm, [[1 => 0.4], [1 => 0.5]], sampler;
            show_progress = false)
        @test output isa GlobalContinuationOutput
        @test length(output.fractions) == length(output.attractors) == 2
        @test all(sum(values(fractions)) ≈ 1.0 for fractions in output.fractions)
        @test all(length(attractors) == 1 for attractors in output.attractors)
        @test isempty(output.quantifiers)
    end

    @testset "Basin grid return object and orientation" begin
        # The origin and ±1 enter the target by step 3; ±4 do not.
        grid = (range(-4.0, 4.0; length = 9), range(0.0, 0.1; length = 2))
        result = basins_of_attraction(contraction_mapper(3), grid; show_progress = false)
        @test result isa ArrayBasinsOfAttraction
        @test size(extract_basins(result)) == (9, 2)
        @test all(extract_basins(result)[:, column] == [-1, -1, -1, 1, 1, 1, -1, -1, -1]
            for column in 1:2)
        @test keys(extract_attractors(result)) == keys(origin_attractor())
    end

    @testset "Attractor-centred sweep preserves absent steps" begin
        attractors = origin_attractor()
        empty_attractors = empty(attractors)
        measures = stability_measures_attractor_centered(
            contraction_system(), [empty_attractors, attractors, empty_attractors],
            [[1 => 0.5], [1 => 0.5], [1 => 0.5]], 1;
            ε = 0.2, grid_delta = 0.2, grid_step = 0.02,
            samples_per_parameter = 8, finite_time = 2,
            proximity_mapper_options = (; Δt = 1, Ttr = 0, consecutive_lost_steps = 3),
            seed = SEED, show_progress = false)
        @test !isempty(measures)
        @test all(length(per_step) == 3 for per_step in values(measures))
        @test all(isempty(per_step[1]) && isempty(per_step[3]) for per_step in values(measures))
        @test measures["basin_stability"][2][1] ≈ 1.0
        @test isempty(stability_measures_attractor_centered(
            contraction_system(), [empty_attractors], [[1 => 0.5]], 1;
            seed = SEED, show_progress = false))
    end

    @testset "AMOC cached-reference smoke checks" begin
        # Exercise real model states, including the two extended references near
        # Hopf. This checks migration mechanics, not their scientific validity.
        cache_path = joinpath(TEST_ROOT, "data", "co2_continuation",
            savename(continuation_config(legacy = true), "jld2"))
        data = JLD2.load(cache_path)
        attractors = data["attractors_cont"]
        on_id = find_on_id(attractors, copy(amoc_params_1xco2))
        pcurve = make_co2_pcurve(amoc_params_1xco2, amoc_params_2xco2, T_VALUES)
        for ppm in [280.0, 448.0, 903.0, 905.8, 906.64]
            @testset "$ppm ppm" begin
                index = only(findall(c -> isapprox(c, ppm; atol = 1e-9), CO2_VALUES))
                ds, _, proximity = amoc3box_1xco2()
                measures = stability_measures_attractor_centered(
                    ds, [attractors[index]], [pcurve[index]], on_id;
                    ε = proximity.ε, finite_time = FINITE_TIME,
                    samples_per_parameter = 8,
                    proximity_mapper_options = (;
                        Ttr = 0.0, Δt = 1.0, stop_at_Δt = true,
                        horizon_limit = 1e2, consecutive_lost_steps = 5000),
                    # A one-step call must keep the original continuation seed.
                    seed = SEED + index - 1, show_progress = false)
                @test all(length(per_step) == 1 for per_step in values(measures))
                fraction = measures["basin_stability"][1][on_id]
                @test 0 <= fraction <= 1
                @test measures["finite_time_basin_stability"][1][on_id] <= fraction
                @test measures["minimal_critical_shock_magnitude"][1][on_id] >= 0
                conditional = only(paper_measure_curve(measures, "mean_convergence_time", on_id, 1))
                @test fraction > 0 ? 0 <= conditional <= 5000 : isnan(conditional)
            end
        end
    end
end

include(joinpath(@__DIR__, "test_attractor_refinement.jl"))
