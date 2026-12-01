# Run from AMOCBox with: julia --project=. --startup-file=no test/runtests.jl
# These checks never write experiment caches, exports, or figures.
using Test, Random, Statistics, TOML, SHA
using DrWatson, JLD2, Attractors, DynamicalSystems

const TEST_ROOT = normpath(joinpath(@__DIR__, ".."))
include(joinpath(TEST_ROOT, "src", "used_dynamical_systems.jl"))
include(joinpath(TEST_ROOT, "src", "attractor_refinement.jl"))
include(joinpath(TEST_ROOT, "src", "attractor_centered_stability.jl"))
include(joinpath(TEST_ROOT, "src", "co2_continuation_config.jl"))
include(joinpath(TEST_ROOT, "src", "resilience_sweep.jl"))
include(joinpath(TEST_ROOT, "src", "attractors_v2_compat.jl"))
include(joinpath(TEST_ROOT, "src", "experiment_io.jl"))

# Preserve the real small-cloud cases from the completed current calculation.
function current_run_raw_attractors()
    run_root = joinpath(TEST_ROOT, "data", "runs", "grid100_basins_20261201")
    manifest = TOML.parsefile(joinpath(run_root, "run_manifest.toml"))
    manifest["status"] == "complete" || error("The test reference run is incomplete.")
    isfile(joinpath(run_root, "completion.json")) || error("The test reference run has no completion marker.")
    relative = only(filter(path -> startswith(path, "cache/co2_continuation/"),
        collect(keys(manifest["cache_sha256"]))))
    path = joinpath(run_root, relative)
    bytes2hex(sha256(read(path))) == manifest["cache_sha256"][relative] ||
        error("The test reference cache failed its integrity check.")
    return JLD2.load(path, "raw_attractors_cont")
end

contraction_rule(u, p, t) = p[1] * u
contraction_system() = DeterministicIteratedMap(contraction_rule, SVector(1.0, 0.0), [0.5])
origin_attractor() = Dict(1 => StateSpaceSet([SVector(0.0, 0.0)]))
function contraction_mapper(cutoff)
    return BasinMapProximity(contraction_system(), origin_attractor();
        ε = 0.2, Δt = 1, Ttr = 0, consecutive_lost_steps = cutoff)
end

@testset "Attractors 2.0.5 analysis" begin
    @test pkgversion(Attractors) == v"2.0.5"

    @testset "Current caches and isolated run paths" begin
        missing_config = Dict("test_missing_cache" => true)
        withenv("AMOCBOX_RUN_ROOT" => nothing) do
            @test experiment_cache_directory("co2_continuation") ==
                joinpath(TEST_ROOT, "data", "co2_continuation", "attractors-2.0.5")
            @test experiment_output_directory() ==
                joinpath(TEST_ROOT, "data", "exports", "attractors-2.0.5")
            @test_throws ErrorException load_experiment_cache("co2_continuation", missing_config)
        end
        mktempdir() do run_root
            withenv("AMOCBOX_RUN_ROOT" => run_root) do
                @test experiment_cache_directory("co2_continuation") ==
                    joinpath(run_root, "cache", "co2_continuation")
                @test experiment_output_directory() == joinpath(run_root, "exports")
                @test_throws ErrorException load_experiment_cache("co2_continuation", missing_config)
                fixture = Dict("test_fixture" => true)
                computed = Ref(0)
                data, path = experiment_cache("co2_continuation", fixture) do _
                    computed[] += 1
                    Dict{String, Any}("value" => 17)
                end
                loaded, loaded_path = experiment_cache("co2_continuation", fixture) do _
                    error("An existing current cache should be loaded.")
                end
                @test computed[] == 1
                @test data["value"] == loaded["value"] == 17
                @test path == loaded_path
                @test dirname(path) == experiment_cache_directory("co2_continuation")
                @test first(load_experiment_cache("co2_continuation", fixture))["value"] == 17
            end
        end
        withenv("AMOCBOX_RUN_ROOT" => "relative/path") do
            @test_throws ArgumentError experiment_run_root()
        end
        @test_throws ArgumentError experiment_cache_directory("invalid")
    end

    @testset "Attractor-centred initial-condition grid" begin
        centre = [0.31, 0.87]
        ics = attractor_centered_grid(centre, 0.2, RESILIENCE_GRID_RESOLUTION)
        @test RESILIENCE_GRID_RESOLUTION == 100
        @test length(ics) == RESILIENCE_SAMPLES == RESILIENCE_GRID_RESOLUTION^2
        @test eltype(ics) == SVector{2, Float64}
        @test allunique(ics)
        sn = sort!(unique(first.(ics)))
        st = sort!(unique(last.(ics)))
        @test length(sn) == length(st) == RESILIENCE_GRID_RESOLUTION
        # Edges are included and the spacing is uniform: 0.4/99 model units = 4/99 g/kg.
        for (axis, c) in ((sn, centre[1]), (st, centre[2]))
            @test first(axis) ≈ c - 0.2 atol = 1e-12
            @test last(axis) ≈ c + 0.2 atol = 1e-12
            @test all(isapprox.(diff(axis), 0.4 / 99; atol = 1e-12))
        end
        # Symmetric about the on-state; the even grid excludes the centre itself.
        @test sum(ics) / length(ics) ≈ SVector(centre...) atol = 1e-12
        @test all(!=(SVector(centre...)), ics)
        # S_N varies fastest (column-major order of the basin matrix).
        @test ics[2][2] == ics[1][2] && ics[2][1] > ics[1][1]
        @test ics[RESILIENCE_GRID_RESOLUTION + 1][1] == ics[1][1]
        @test ics[RESILIENCE_GRID_RESOLUTION + 1][2] > ics[1][2]
        @test_throws ArgumentError attractor_centered_grid(centre, 0.2, 1)
        @test_throws ArgumentError attractor_centered_grid(centre, 0.0, 100)
        @test_throws ArgumentError attractor_centered_grid([0.0, 0.0, 0.0], 0.2, 100)
        # The exported paper basin grids use the same axes and mapper settings.
        @test RESILIENCE_GRID_DELTA == 0.2
        @test ics == vec([SVector(x, y)
            for x in range(centre[1] - RESILIENCE_GRID_DELTA, centre[1] + RESILIENCE_GRID_DELTA; length = 100),
                y in range(centre[2] - RESILIENCE_GRID_DELTA, centre[2] + RESILIENCE_GRID_DELTA; length = 100)])
        @test resilience_proximity_options(CONSECUTIVE_LOST_STEPS) == (; Ttr = 0.0, Δt = 1.0,
            stop_at_Δt = true, horizon_limit = 1e2, consecutive_lost_steps = 100_000)
        @test amoc3box_1xco2()[3].ε == 0.005
    end

    @testset "Seeded continuation initial-condition sequence" begin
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
            ε = 0.2, grid_delta = 0.2, grid_resolution = 3, finite_time = 2,
            proximity_mapper_options = (; Δt = 1, Ttr = 0, consecutive_lost_steps = 3),
            show_progress = false)
        @test !isempty(measures)
        @test all(length(per_step) == 3 for per_step in values(measures))
        @test all(isempty(per_step[1]) && isempty(per_step[3]) for per_step in values(measures))
        @test measures["basin_stability"][2][1] ≈ 1.0
        @test isempty(stability_measures_attractor_centered(
            contraction_system(), [empty_attractors], [[1 => 0.5]], 1;
            show_progress = false))
    end

    @testset "Grid sweep is deterministic and exact" begin
        # 4 × 4 grid over ±0.3: |u| ∈ {0.1√2, √0.1, 0.3√2}. One halving step is
        # allowed, so only the four corners stay outside ε = 0.2 and are unassigned.
        # Attractors.jl sets the convergence time of the four points that start
        # inside ε to zero; the other eight converge after one step: 8/12.
        sweep() = stability_measures_attractor_centered(
            contraction_system(), [origin_attractor()], [[1 => 0.5]], 1;
            ε = 0.2, grid_delta = 0.3, grid_resolution = 4, finite_time = 2,
            proximity_mapper_options = (; Δt = 1, Ttr = 0, consecutive_lost_steps = 1),
            show_progress = false)
        measures = sweep()
        @test measures["basin_stability"][1][1] ≈ 12 / 16
        @test measures["minimal_critical_shock_magnitude"][1][1] ≈ 0.3 * sqrt(2)
        @test only(paper_measure_curve(measures, "mean_convergence_time", 1, 1)) ≈ 2 / 3
        @test isequal(sweep(), measures)
    end

    @testset "AMOC cached-reference smoke checks" begin
        # Exercise real model states, including the two extended references near
        # Hopf. This checks accumulator mechanics using the raw search output.
        attractors = current_run_raw_attractors()
        on_id = find_on_id(attractors, copy(amoc_params_1xco2))
        pcurve = make_co2_pcurve(amoc_params_1xco2, amoc_params_2xco2, T_VALUES)
        for ppm in [280.0, 448.0, 903.0, 905.8, 906.64]
            @testset "$ppm ppm" begin
                index = only(findall(c -> isapprox(c, ppm; atol = 1e-9), CO2_VALUES))
                ds, _, proximity = amoc3box_1xco2()
                measures = stability_measures_attractor_centered(
                    ds, [attractors[index]], [pcurve[index]], on_id;
                    ε = proximity.ε, finite_time = FINITE_TIME,
                    grid_resolution = 4,
                    proximity_mapper_options = (;
                        Ttr = 0.0, Δt = 1.0, stop_at_Δt = true,
                        horizon_limit = 1e2, consecutive_lost_steps = 5000),
                    show_progress = false)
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
