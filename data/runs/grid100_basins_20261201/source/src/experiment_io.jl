# Current experiment caches and review exports, with isolated run support.
using DrWatson
using Attractors

const AMOCBOX_ATTRACTORS_VERSION = v"2.0.5"
const AMOCBOX_CACHE_NAMESPACE = "attractors-2.0.5"

function require_current_attractors()
    Base.pkgversion(Attractors) == AMOCBOX_ATTRACTORS_VERSION || error(
        "This experiment requires Attractors $(AMOCBOX_ATTRACTORS_VERSION). Activate the AMOCBox project.")
end

function experiment_cache_directory(kind::AbstractString)
    kind in ("co2_continuation", "co2_continuation_finite_horizon") ||
        throw(ArgumentError("Unknown experiment cache kind: $kind"))
    run_root = experiment_run_root()
    if !isnothing(run_root)
        return joinpath(run_root, "cache", kind)
    end
    base = normpath(joinpath(@__DIR__, "..", "data", kind))
    return joinpath(base, AMOCBOX_CACHE_NAMESPACE)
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
    return normpath(joinpath(@__DIR__, "..", "data", "exports", AMOCBOX_CACHE_NAMESPACE))
end

function load_experiment_cache(kind::AbstractString, config)
    path = joinpath(experiment_cache_directory(kind), savename(config, "jld2"))
    isfile(path) || error(
        "Missing $(AMOCBOX_CACHE_NAMESPACE) cache: $path. Run the corresponding experiment first.")
    return wload(path), path
end

function experiment_cache(f::Function, kind::AbstractString, config)
    require_current_attractors()
    return produce_or_load(f, config, experiment_cache_directory(kind); suffix = "jld2")
end
