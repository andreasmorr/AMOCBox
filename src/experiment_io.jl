# Version-separated experiment caches and review exports; paper-v1 is load-only.
using DrWatson
using Attractors

const AMOCBOX_ATTRACTORS_VERSION = v"2.0.5"
const AMOCBOX_CURRENT_CACHE_SOURCE = "attractors-2.0.5"

function selected_cache_source()
    source = get(ENV, "AMOCBOX_CACHE_SOURCE", AMOCBOX_CURRENT_CACHE_SOURCE)
    source in (AMOCBOX_CURRENT_CACHE_SOURCE, "paper-v1") || throw(ArgumentError(
        "AMOCBOX_CACHE_SOURCE must be $(AMOCBOX_CURRENT_CACHE_SOURCE) or paper-v1; got $source"))
    return source
end

function require_current_attractors()
    Base.pkgversion(Attractors) == AMOCBOX_ATTRACTORS_VERSION || error(
        "This experiment requires Attractors $(AMOCBOX_ATTRACTORS_VERSION). Activate the AMOCBox project.")
end

function experiment_cache_directory(kind::AbstractString)
    kind in ("co2_continuation", "co2_continuation_finite_horizon") ||
        throw(ArgumentError("Unknown experiment cache kind: $kind"))
    source = selected_cache_source()
    run_root = experiment_run_root()
    if !isnothing(run_root)
        source == "paper-v1" && error("An isolated full-suite run cannot use legacy paper caches.")
        return joinpath(run_root, "cache", kind)
    end
    base = normpath(joinpath(@__DIR__, "..", "data", kind))
    return source == "paper-v1" ? base : joinpath(base, source)
end

function experiment_run_root()
    root = get(ENV, "AMOCBOX_RUN_ROOT", "")
    isempty(root) && return nothing
    isabspath(root) || throw(ArgumentError("AMOCBOX_RUN_ROOT must be an absolute path."))
    return normpath(root)
end

function experiment_output_directory()
    root = experiment_run_root()
    isnothing(root) || return joinpath(root, "exports")
    return normpath(joinpath(@__DIR__, "..", "data", "exports", selected_cache_source()))
end

function load_experiment_cache(kind::AbstractString, config)
    # Historical v1 caches predate automatic refinement. Reading them is explicit
    # and must never imply that the new search settings produced those results.
    cache_config = selected_cache_source() == "paper-v1" ?
        filter(pair -> first(pair) != "search", config) : config
    path = joinpath(experiment_cache_directory(kind), savename(cache_config, "jld2"))
    isfile(path) || error(
        "Missing $(selected_cache_source()) cache: $path. " *
        (selected_cache_source() == "paper-v1" ?
            "Legacy paper caches are load-only and will never be recomputed here." :
            "Run the corresponding Attractors 2.0.5 experiment first; legacy caches are not reused automatically."))
    return wload(path), path
end

function experiment_cache(f::Function, kind::AbstractString, config)
    selected_cache_source() == "paper-v1" && return load_experiment_cache(kind, config)
    require_current_attractors()
    return produce_or_load(f, config, experiment_cache_directory(kind); suffix = "jld2")
end

function require_fresh_export_source()
    selected_cache_source() == "paper-v1" && error(
        "paper-v1 supports metric exports from existing caches only. Basin grids and trajectories " *
        "require fresh integration; reproduce them using the recorded historical source and environments/paper-v1.")
    require_current_attractors()
end
