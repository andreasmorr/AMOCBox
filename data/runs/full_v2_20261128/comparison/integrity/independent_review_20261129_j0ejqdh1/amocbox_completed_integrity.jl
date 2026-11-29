using TOML, SHA, JLD2, CSV, DataFrames, Attractors, DynamicalSystems, LinearAlgebra, Statistics, DrWatson
repo = "/Users/andreasmorr/Projects/AMOCResilience/AMOCBox"
runroot = joinpath(repo,"data/runs/full_v2_20261128")
m = TOML.parsefile(joinpath(runroot,"run_manifest.toml"))
hashfile(p) = bytes2hex(sha256(read(p)))
@assert m["status"] == "complete"
@assert m["package_versions"]["Attractors"] == "2.0.5"
@assert m["package_versions"]["DynamicalSystems"] == "3.7.0"
@assert string(pkgversion(Attractors)) == "2.0.5"
@assert string(pkgversion(DynamicalSystems)) == "3.7.0"
for (section,directory) in (("source_sha256","source"),("export_sha256","exports"),("diagnostic_sha256","diagnostics"),("cache_sha256",""))
    for (relative,expected) in m[section]
        @assert hashfile(joinpath(runroot,directory,relative)) == expected (section,relative)
    end
    println("HASH_PASS ",section," ",length(m[section]))
end
println("MANIFEST_SHA256 ",hashfile(joinpath(runroot,"run_manifest.toml")))
frozenmanifest=TOML.parsefile(joinpath(runroot,"source/Manifest.toml"))
@assert frozenmanifest["deps"]["Attractors"][1]["version"] == "2.0.5"
@assert frozenmanifest["deps"]["DynamicalSystems"][1]["version"] == "3.7.0"
include(joinpath(runroot,"source/src/used_dynamical_systems.jl"))
include(joinpath(runroot,"source/src/co2_continuation_config.jl"))
include(joinpath(runroot,"source/src/resilience_sweep.jl"))
@assert continuation_config() == m["continuation_config"]
@assert attractor_search_settings() == m["search_settings"]
basefile=only([p for p in keys(m["cache_sha256"]) if startswith(p,"cache/co2_continuation/")])
finitefile=only([p for p in keys(m["cache_sha256"]) if startswith(p,"cache/co2_continuation_finite_horizon/")])
b=JLD2.load(joinpath(runroot,basefile)); f=JLD2.load(joinpath(runroot,finitefile))
@assert b["search_settings"] == m["search_settings"]
legacyfile=joinpath(repo,"data/co2_continuation",savename(continuation_config(legacy=true),"jld2"))
legacy=JLD2.load(legacyfile)
@assert isequal(b["raw_attractors_cont"],legacy["attractors_cont"])
println("RAW_EXACT_LEGACY true; legacycache_sha256 ",hashfile(legacyfile))
raw,refs,audits=b["raw_attractors_cont"],b["attractors_cont"],b["attractor_refinement_audit"]
@assert length(raw)==length(refs)==length(T_VALUES)==52
on=find_on_id(refs,copy(amoc_params_1xco2)); pc=make_co2_pcurve(amoc_params_1xco2,amoc_params_2xco2,T_VALUES)
accepted=filter(a->a["accepted"],audits); rejected=filter(a->!a["accepted"],audits)
@assert length(audits)==97 && length(accepted)==95
@assert count(a->a["attractor_id"]==on && a["accepted"],audits)==48
maxres=0.0; maxcorr=0.0; maxduration=0.0
for a in audits
    i,id=a["step"],a["attractor_id"]
    @assert a["settings"] == m["search_settings"]["refinement"]
    @assert a["source_sha256"] == m["source_sha256"]["src/attractor_refinement.jl"]
    @assert a["parameter_updates"] == pc[i]
    if a["accepted"]
        @assert a["reason"] == "verified_stable_equilibrium"
        @assert length(refs[i][id])==1 && collect(first(refs[i][id]))==a["root"]
        @assert a["root_residual"]<=1e-12 && a["root_position_correction"]<=1e-10
        @assert a["root_start_agreement"]<=1e-8 && a["max_raw_root_distance"]<=.05
        @assert maximum(a["eigenvalues_real"]) < -1e-10
        @assert a["verification_duration"]<=200000
        @assert length(a["trajectory_checks"])>=4
        @assert all(c->c["passed"] && c["maximum_terminal_distance"]<=c["required_distance"] && c["required_distance"]<=1e-6,a["trajectory_checks"])
        ds,_,_=amoc3box_1xco2(); set_parameters!(ds,pc[i]); p=current_parameters(ds)
        u=a["root"]; value=amoc_rule(u,p,0.0); J=Matrix(jacobian(ds)(u,p,0.0))
        @assert norm(value,Inf)<=1e-12 && norm(J\value,Inf)<=1e-10
        @assert maximum(real.(eigvals(J))) < -1e-10
        @assert all(sign(amoc_strength(u,p))==sign(amoc_strength(v,p)) for v in raw[i][id])
    else
        @assert isequal(refs[i][id],raw[i][id])
        @assert a["reason"]=="trajectory_not_converged"
    end
end
println("REFINEMENT_PASS 95/97; ON 48/48; rejected=",[(CO2_VALUES[a["step"]],a["attractor_id"]) for a in rejected])
println("ACCEPTED_MAX_RESIDUAL ",maximum(a["root_residual"] for a in accepted),"; MAX_POSITION_CORRECTION ",maximum(a["root_position_correction"] for a in accepted),"; MAX_DURATION ",maximum(a["verification_duration"] for a in accepted))
@assert length(b["nls_measures"])==length(f["nls_measures"])==17
@assert all(length(v)==52 for cache in (b,f) for v in values(cache["nls_measures"]))
@assert count(haskey(a,on) for a in refs)==48
for (filename,cache,expectedrows) in (("resilience_vs_co2_boxmodel.csv",b,289),("resilience_vs_co2_boxmodel_T5000.csv",f,144))
    rows=CSV.read(joinpath(runroot,"exports",filename),DataFrame)
    @assert nrow(rows)==expectedrows
    for row in eachrow(rows)
        i=only(findall(==(row.co2_ppm),CO2_VALUES))
        if row.measure=="amoc_strength_sv"
            p=amoc_params_1xco2 .+ T_VALUES[i].*(amoc_params_2xco2 .- amoc_params_1xco2)
            id=row.attractor=="on" ? on : only(keys(refs[i]))
            expected=amoc_strength(vec(mean(Matrix(refs[i][id]);dims=1)),p)/1e6
        elseif row.measure=="local_resilience"
            expected=1/cache["nls_measures"]["characteristic_return_time"][i][on]
        else
            expected=paper_measure_curve(cache["nls_measures"],row.measure,on,52)[i]
        end
        @assert isequal(row.value,expected) (filename,row.co2_ppm,row.measure,row.value,expected)
    end
    println("METRICS_EXACT_CACHE ",filename," ",nrow(rows))
end
for i in findall(a->haskey(a,on),refs)
    lb=b["nls_measures"]["basin_stability"][i][on]; fb=f["nls_measures"]["basin_stability"][i][on]
    @assert 0<=fb<=lb+1e-12 && lb<=1+1e-12
    @assert abs(fb*10000-round(fb*10000))<1e-7 && abs(lb*10000-round(lb*10000))<1e-7
    @assert f["nls_measures"]["minimal_critical_shock_magnitude"][i][on]<=b["nls_measures"]["minimal_critical_shock_magnitude"][i][on]+1e-12
    ft=paper_measure_curve(f["nls_measures"],"mean_convergence_time",on,52)[i]
    bt=paper_measure_curve(b["nls_measures"],"mean_convergence_time",on,52)[i]
    @assert 0<=ft<=5000 && ft<=bt+1e-9 && bt<=100000
end
println("HORIZON_INVARIANTS_PASS 48levels; 10000sample_counts")
println("CACHE/REFERENCE/PROVENANCE AUDIT PASS")
