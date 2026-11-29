# Export the preserved, unrefined continuation references without recomputation.
using JLD2, Attractors, DynamicalSystems, StaticArrays
using DrWatson, CSV, DataFrames, SHA, TOML, Dates

const REPO = normpath(joinpath(@__DIR__, "..", "..", "..", ".."))
const CONFIG_SOURCE = joinpath(REPO, "src", "co2_continuation_config.jl")
include(CONFIG_SOURCE)

file_sha256(path) = bytes2hex(open(sha256, path))

function main()
    source = joinpath(REPO, "data", "co2_continuation",
        savename(continuation_config(legacy = true), "jld2"))
    before_hash = file_sha256(source)
    data = JLD2.load(source)
    raw = data["attractors_cont"]
    length(raw) == length(T_VALUES) == 52 || error("Unexpected continuation length")

    rows = DataFrame(step = Int[], co2_ppm = Float64[], attractor_id = Int[],
        point_index = Int[], S_N = Float64[], S_T = Float64[])
    for (step, attractors) in enumerate(raw)
        for id in sort!(collect(keys(attractors)))
            for (point_index, point) in enumerate(attractors[id])
                length(point) == 2 || error("Unexpected state dimension")
                all(isfinite, point) || error("Non-finite reference coordinates")
                push!(rows, (step, CO2_VALUES[step], id, point_index, point[1], point[2]))
            end
        end
    end

    output = joinpath(@__DIR__, "raw_attractor_points.csv")
    CSV.write(output, rows)
    restored = CSV.read(output, DataFrame)
    isequal(rows, restored) || error("CSV round-trip changed reference coordinates")
    after_hash = file_sha256(source)
    before_hash == after_hash || error("Source cache changed during extraction")

    provenance = Dict(
        "created_utc" => string(now(UTC)) * "Z",
        "purpose" => "Preserved paper-cache raw attractor references; no integration or refinement performed",
        "source_cache" => relpath(source, REPO),
        "source_cache_sha256_before" => before_hash,
        "source_cache_sha256_after" => after_hash,
        "source_cache_bytes" => filesize(source),
        "source_key" => "attractors_cont",
        "config_source" => relpath(CONFIG_SOURCE, REPO),
        "config_source_sha256" => file_sha256(CONFIG_SOURCE),
        "export_script_sha256" => file_sha256(@__FILE__),
        "output_file" => basename(output),
        "output_sha256" => file_sha256(output),
        "coordinate_units" => "model salinity units; multiply differences by 10 for g/kg",
        "step_count" => length(raw),
        "attractor_count" => sum(length, raw),
        "point_count" => nrow(rows),
        "t_values" => collect(T_VALUES),
        "co2_values" => collect(CO2_VALUES),
        "julia_version" => string(VERSION),
        "attractors_version_used_for_deserialization" => string(pkgversion(Attractors)),
        "csv_roundtrip_exact" => true,
        "source_unchanged" => true,
    )
    open(joinpath(@__DIR__, "raw_attractor_points_provenance.toml"), "w") do io
        TOML.print(io, provenance; sorted = true)
    end
    println("Exported $(nrow(rows)) points from $(length(raw)) steps and $(sum(length, raw)) attractors.")
    println("Source SHA256: $before_hash")
    println("CSV SHA256: $(file_sha256(output))")
end

main()
