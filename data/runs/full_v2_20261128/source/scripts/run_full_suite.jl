#!/usr/bin/env julia
# One fresh, isolated run. No production results are published by this script.
using Dates, SHA, TOML, Pkg, Logging
using Attractors, DynamicalSystems, CSV, DataFrames

const FULL_SUITE_REPOSITORY = normpath(joinpath(@__DIR__, ".."))

function full_suite_arguments(args)
    options = Dict{String, String}()
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--fresh"
            i += 1 # Fresh is always the default; existing runs cannot be resumed.
        elseif arg in ("--run-id", "--runs-dir")
            i < length(args) || throw(ArgumentError("$arg requires a value."))
            haskey(options, arg) && throw(ArgumentError("Repeated option: $arg"))
            options[arg] = args[i + 1]
            i += 2
        else
            throw(ArgumentError("Unknown option: $arg. Use --run-id NAME and optionally --runs-dir PATH."))
        end
    end
    run_id = get(options, "--run-id", Dates.format(now(UTC), "yyyymmddTHHMMSS") * "Z-" * string(getpid()))
    occursin(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,95}$", run_id) ||
        throw(ArgumentError("Run IDs must contain only letters, numbers, dots, underscores, or hyphens (maximum 96 characters)."))
    return (; run_id, runs_dir = abspath(get(options, "--runs-dir", joinpath(FULL_SUITE_REPOSITORY, "data", "runs"))))
end

function prepare_fresh_run(run_root)
    get(ENV, "AMOCBOX_CACHE_SOURCE", "attractors-2.0.5") == "attractors-2.0.5" ||
        error("A full fresh run requires Attractors 2.0.5, never paper-v1 cache access.")
    if ispath(run_root)
        isdir(run_root) && isempty(readdir(run_root)) ||
            error("Refusing to reuse a nonempty run path: $run_root")
    else
        mkpath(run_root)
    end
    mkdir(joinpath(run_root, ".running"))
    return run_root
end

_suite_utc() = Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS") * "Z"
_suite_hash(path) = bytes2hex(sha256(read(path)))

function _suite_git(repository, arguments)
    command = Cmd(Cmd(vcat(["git"], arguments)); dir = repository)
    output = readchomp(pipeline(ignorestatus(command); stderr = devnull))
    return isempty(output) ? "unavailable" : output
end

function _suite_manifest(path, manifest)
    temporary = path * ".tmp"
    open(temporary, "w") do io
        TOML.print(io, manifest; sorted = true)
    end
    mv(temporary, path; force = true)
end

function _suite_source_snapshot(repository, run_root)
    destination = joinpath(run_root, "source")
    files = ["Project.toml", "Manifest.toml"]
    for directory in ("src", "scripts", "test")
        isdir(joinpath(repository, directory)) || continue
        for (root, _, names) in walkdir(joinpath(repository, directory)), name in names
            splitext(name)[2] in (".jl", ".py", ".sh") || continue
            push!(files, relpath(joinpath(root, name), repository))
        end
    end
    hashes = Dict{String, String}()
    for relative in sort!(files)
        source = joinpath(repository, relative)
        target = joinpath(destination, relative)
        mkpath(dirname(target))
        cp(source, target)
        hashes[relative] = _suite_hash(target)
        hashes[relative] == _suite_hash(source) || error("Source changed during snapshot: $relative")
    end
    return destination, hashes
end

function _suite_module(label, path)
    stage = Module(gensym(label))
    Core.eval(stage, :(include(path::AbstractString) = Base.include($stage, path)))
    Base.include(stage, path)
    return stage
end

function _suite_diagnostics(baseline, run_root)
    data = baseline.data
    directory = joinpath(run_root, "diagnostics")
    mkpath(directory)
    for (key, filename) in (("raw_attractors_cont", "raw_attractor_points.csv"),
            ("attractors_cont", "refined_attractor_points.csv"))
        rows = DataFrame(step = Int[], co2_ppm = Float64[], attractor_id = Int[],
            state = String[], point_index = Int[], S_N = Float64[], S_T = Float64[], q_sv = Float64[])
        for (i, attractors) in enumerate(data[key])
            parameters = copy(baseline.amoc_params_1xco2)
            for (index, value) in baseline.pcurve[i]
                parameters[index] = value
            end
            for id in sort!(collect(keys(attractors))), (j, point) in enumerate(attractors[id])
                push!(rows, (i, baseline.CO2_VALUES[i], id, id == baseline.on_id ? "on" : "off",
                    j, point[1], point[2], baseline.amoc_strength(point, parameters) / 1e6))
            end
        end
        CSV.write(joinpath(directory, filename), rows)
    end
    rows = DataFrame(step = Int[], co2_ppm = Float64[], attractor_id = Int[], accepted = Bool[],
        reason = String[], raw_point_count = Int[], refined_point_count = Int[],
        root_S_N = Float64[], root_S_T = Float64[], root_residual = Float64[],
        root_position_correction = Float64[], max_raw_root_distance = Float64[], source_sha256 = String[])
    for a in data["attractor_refinement_audit"]
        i, id = a["step"], a["attractor_id"]
        root = get(a, "root", [NaN, NaN])
        push!(rows, (i, baseline.CO2_VALUES[i], id, a["accepted"], a["reason"], a["raw_point_count"],
            length(data["attractors_cont"][i][id]), root[1], root[2], get(a, "root_residual", NaN),
            get(a, "root_position_correction", NaN), get(a, "max_raw_root_distance", NaN), a["source_sha256"]))
    end
    CSV.write(joinpath(directory, "refinement_audit.csv"), rows)
end

"""Validate a finished candidate before creating its completion sentinel."""
function validate_full_suite_exports(directory; expected_on_steps = 48, grid_resolution = 60,
        trajectory_end = 3000, trajectory_step = 1)
    baseline = CSV.read(joinpath(directory, "resilience_vs_co2_boxmodel.csv"), DataFrame)
    finite = CSV.read(joinpath(directory, "resilience_vs_co2_boxmodel_T5000.csv"), DataFrame)
    levels = sort!(unique(baseline.co2_ppm[(baseline.measure .== "amoc_strength_sv") .& (baseline.attractor .== "on")]))
    length(levels) == expected_on_steps || error("Expected $expected_on_steps on-state levels; got $(length(levels)).")
    full_measures = Set(["amoc_strength_sv", "characteristic_return_time", "local_resilience",
        "mean_convergence_time", "basin_stability", "minimal_critical_shock_magnitude"])
    finite_measures = Set(["mean_convergence_time", "basin_stability", "minimal_critical_shock_magnitude"])
    for (table, measures) in ((baseline[baseline.attractor .== "on", :], full_measures), (finite, finite_measures))
        nrow(table) == length(measures) * expected_on_steps || error("Metric table has incomplete or duplicate rows.")
        all(==("on"), table.attractor) || error("Unexpected branch in finite metrics.")
        all(isfinite, table.value) || error("Nonfinite metric export.")
        for level in levels
            rows = table[table.co2_ppm .== level, :]
            Set(rows.measure) == measures && nrow(rows) == length(measures) || error("Incomplete metrics at $level ppm.")
        end
    end
    off = baseline[baseline.attractor .!= "on", :]
    all(==("off"), off.attractor) && all(==("amoc_strength_sv"), off.measure) && all(isfinite, off.value) ||
        error("Unexpected non-on metric rows.")
    expected_files = Set(["resilience_vs_co2_boxmodel.csv", "resilience_vs_co2_boxmodel_T5000.csv"])
    for level in levels
        tag = "$(round(Int, level))ppm"
        for family in ("attractors", "basin", "trajectories")
            push!(expected_files, "$(family)_$(tag).csv")
        end
        attractors = CSV.read(joinpath(directory, "attractors_$tag.csv"), DataFrame)
        nrow(attractors) == 2 && Set(attractors.state) == Set(["on", "off"]) || error("Incomplete attractor export at $tag.")
        all(isfinite, Matrix(attractors[:, [:S_N, :S_T, :q]])) || error("Nonfinite attractor export at $tag.")
        basin = CSV.read(joinpath(directory, "basin_$tag.csv"), DataFrame)
        nrow(basin) == grid_resolution^2 || error("Incomplete basin grid at $tag.")
        length(unique(basin.S_N)) == length(unique(basin.S_T)) == grid_resolution || error("Malformed basin grid at $tag.")
        nrow(unique(basin[:, [:S_N, :S_T]])) == grid_resolution^2 || error("Duplicate basin locations at $tag.")
        all(isfinite, Matrix(basin[:, [:S_N, :S_T]])) || error("Nonfinite basin coordinates at $tag.")
        trajectories = CSV.read(joinpath(directory, "trajectories_$tag.csv"), DataFrame)
        Set(trajectories.traj_id) == Set(1:4) || error("Missing trajectory at $tag.")
        all(isfinite, Matrix(trajectories[:, [:time, :S_N, :S_T, :q]])) || error("Nonfinite trajectory at $tag.")
        for id in 1:4
            times = trajectories.time[trajectories.traj_id .== id]
            times == collect(0:trajectory_step:trajectory_end) || error("Incomplete trajectory $id at $tag.")
        end
    end
    actual_files = Set(filter(name -> endswith(name, ".csv"), readdir(directory)))
    actual_files == expected_files || error("Unexpected or missing CSV exports.")
    return Dict("on_state_levels" => length(levels), "export_csv_files" => length(actual_files),
        "baseline_metric_rows" => nrow(baseline), "finite_metric_rows" => nrow(finite),
        "off_amoc_levels" => collect(off.co2_ppm),
        "basin_files" => length(levels), "trajectory_files" => length(levels), "attractor_files" => length(levels))
end

function run_full_suite(; run_id, runs_dir = joinpath(FULL_SUITE_REPOSITORY, "data", "runs"),
        repository = FULL_SUITE_REPOSITORY, expected_on_steps = 48, strict_full_settings = true)
    occursin(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,95}$", run_id) || throw(ArgumentError("Invalid run ID."))
    run_root = prepare_fresh_run(joinpath(abspath(runs_dir), run_id))
    manifest_path = joinpath(run_root, "run_manifest.toml")
    manifest = Dict{String, Any}("run_id" => run_id, "status" => "running", "started_utc" => _suite_utc(),
        "run_root" => run_root, "julia_version" => string(VERSION), "package_versions" => Dict(
            "Attractors" => string(pkgversion(Attractors)), "DynamicalSystems" => string(pkgversion(DynamicalSystems))),
        "stage_wall_seconds" => Dict{String, Float64}(), "completed_stages" => String[])
    started = time_ns()
    original_project = Base.active_project()
    try
        source, hashes = _suite_source_snapshot(repository, run_root)
        manifest["source_sha256"] = hashes
        manifest["source_snapshot"] = source
        manifest["git_head"] = _suite_git(repository, ["rev-parse", "HEAD"])
        manifest["git_status"] = _suite_git(repository, ["status", "--porcelain"])
        _suite_manifest(manifest_path, manifest)
        open(joinpath(run_root, "run.log"), "w") do log
            redirect_stdout(log) do
                redirect_stderr(log) do
                    with_logger(SimpleLogger(log)) do
                        withenv("AMOCBOX_RUN_ROOT" => run_root, "AMOCBOX_CACHE_SOURCE" => "attractors-2.0.5",
                                "AMOCBOX_SHOW_PROGRESS" => "false") do
                            Pkg.activate(source; io = log)
                            config = _suite_module(:SuiteSettings, joinpath(source, "src", "co2_continuation_config.jl"))
                            if strict_full_settings
                                expected_grid = sort!(unique(vcat(collect(range(0.0, 2.4; step = 0.05)), [2.225, 2.235, 2.238])))
                                length(config.T_VALUES) == 52 && config.CONTINUATION_SAMPLES == 100 &&
                                    config.RESILIENCE_SAMPLES == 10_000 && config.CONSECUTIVE_LOST_STEPS == 100_000 &&
                                    config.FINITE_HORIZON_YEARS == 5000 && config.COMPUTE_STABILITY &&
                                    config.T_VALUES == expected_grid && config.SEED == 1234 &&
                                    config.FINITE_TIME == 1000.0 || error("Configuration differs from the full paper suite.")
                            end
                            manifest["continuation_config"] = Base.invokelatest(config.continuation_config)
                            manifest["search_settings"] = Base.invokelatest(config.attractor_search_settings)
                            _suite_manifest(manifest_path, manifest)
                            for label in ("baseline", "finite_horizon", "basins_and_trajectories")
                                manifest["active_stage"] = label
                                _suite_manifest(manifest_path, manifest)
                                @info "Starting stage: $label"
                                stage_started = time_ns()
                                if label == "baseline"
                                    baseline = _suite_module(:SuiteBaseline, joinpath(source, "scripts", "amoc3box_co2_continuation.jl"))
                                    Base.invokelatest(_suite_diagnostics, baseline, run_root)
                                    on_audits = filter(a -> a["attractor_id"] == baseline.on_id, baseline.data["attractor_refinement_audit"])
                                    length(on_audits) == expected_on_steps && all(a -> a["accepted"], on_audits) ||
                                        error("The full suite requires verified on-state references at every expected level.")
                                elseif label == "finite_horizon"
                                    stage = _suite_module(:SuiteFinite, joinpath(source, "scripts", "amoc3box_finite_horizon_resilience.jl"))
                                    Base.invokelatest(stage.run_finite_horizon_resilience, 5000)
                                else
                                    stage = _suite_module(:SuiteExports, joinpath(source, "scripts", "amoc3box_export_paper_data.jl"))
                                    Base.invokelatest(stage.main)
                                end
                                manifest["stage_wall_seconds"][label] = (time_ns() - stage_started) / 1e9
                                push!(manifest["completed_stages"], label)
                                _suite_manifest(manifest_path, manifest)
                                @info "Finished stage: $label"
                            end
                            export_module = _suite_module(:SuiteExportSettings, joinpath(source, "scripts", "amoc3box_export_paper_data.jl"))
                            manifest["validation"] = validate_full_suite_exports(joinpath(run_root, "exports");
                                expected_on_steps, grid_resolution = export_module.GRID_RES,
                                trajectory_end = export_module.T_MAX, trajectory_step = export_module.DT_TRAJ)
                            if strict_full_settings
                                manifest["validation"]["baseline_metric_rows"] == 289 &&
                                    manifest["validation"]["off_amoc_levels"] == [910.0] ||
                                    error("Unexpected full-suite AMOC branch coverage.")
                            end
                            manifest["export_sha256"] = Dict(name => _suite_hash(joinpath(run_root, "exports", name))
                                for name in readdir(joinpath(run_root, "exports")))
                            manifest["diagnostic_sha256"] = Dict(name => _suite_hash(joinpath(run_root, "diagnostics", name))
                                for name in readdir(joinpath(run_root, "diagnostics")))
                            manifest["cache_sha256"] = Dict(relpath(joinpath(root, name), run_root) => _suite_hash(joinpath(root, name))
                                for (root, _, names) in walkdir(joinpath(run_root, "cache")) for name in names if endswith(name, ".jld2"))
                            all(_suite_hash(joinpath(source, path)) == hash for (path, hash) in hashes) ||
                                error("The frozen source snapshot changed during execution.")
                        end
                    end
                end
            end
        end
        manifest["status"] = "complete"
        manifest["finished_utc"] = _suite_utc()
        manifest["wall_seconds"] = (time_ns() - started) / 1e9
        delete!(manifest, "active_stage")
        _suite_manifest(manifest_path, manifest)
        nfiles = manifest["validation"]["export_csv_files"]
        # run_id is restricted to JSON-safe ASCII above; all other fields are literals/numbers.
        marker = "{\"status\":\"complete\",\"run_id\":\"$run_id\",\"expected_export_csv_files\":$(3expected_on_steps + 2),\"actual_export_csv_files\":$nfiles,\"stages_completed\":3}\n"
        write(joinpath(run_root, "completion.json.tmp"), marker)
        mv(joinpath(run_root, "completion.json.tmp"), joinpath(run_root, "completion.json"))
        return run_root
    catch err
        manifest["status"] = "failed"
        manifest["finished_utc"] = _suite_utc()
        manifest["wall_seconds"] = (time_ns() - started) / 1e9
        manifest["error"] = sprint(showerror, err, catch_backtrace())
        _suite_manifest(manifest_path, manifest)
        open(joinpath(run_root, "run.log"), "a") do io
            println(io, manifest["error"])
        end
        rethrow()
    finally
        rm(joinpath(run_root, ".running"); force = true, recursive = true)
        if !isnothing(original_project) && Base.active_project() != original_project
            Pkg.activate(dirname(original_project); io = devnull)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS == ["--help"]
        println("julia --project=. scripts/run_full_suite.jl [--fresh] [--run-id NAME] [--runs-dir PATH]")
        println("Always starts fresh. Existing nonempty runs are refused. Results stay isolated until reviewed.")
    else
        run_full_suite(; full_suite_arguments(ARGS)...)
    end
end
