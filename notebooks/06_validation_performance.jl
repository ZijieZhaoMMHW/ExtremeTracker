# %% [markdown]
# # 06 · MATLAB agreement and performance results
# Rerun exact comparisons with the packaged MATLAB fixtures, then display recorded full real-data timings and current warm synthetic four-dimensional measurements in the notebook environment.
# Equal event counts alone do not establish agreement; full fields and space-time membership are also compared.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
using Random
# %% [markdown]
# ## Rerun small MATLAB numeric references
# The figure counts fixtures recomputed here and verified exactly. A case has different meanings across categories, so the bars are not a common statistical denominator or a coverage percentage.
# Additional function and numeric checks appear in notebooks 04/05 and standard `Pkg.test()`.
# %%
verified=Dict("Overlap 3D"=>0,"Regular 4D"=>0,"LLC 4D"=>0)
@testset "Recomputed exact MATLAB fixture comparisons" begin
    f=matread(joinpath(ROOT,"test","fixtures","overlap.mat"))
    for i in eachindex(f["inputs"])
        @test isempty(f["errors"][i])
        actual=track_mhw_3d(f["inputs"][i],vec(f["lon"]),vec(f["lat"]))
        expected=overlap_from_mat(f["outputs"][i])
        @test strict_overlap_equal(actual,expected)
        @test partition_equal(actual,expected,size(f["inputs"][i]))
        verified["Overlap 3D"]+=1
    end
    f=matread(joinpath(ROOT,"test","fixtures","lonlat4d.mat"))
    for i in eachindex(f["masks"])
        actual,_=track_mhw_4d_lonlat(f["masks"][i];min_duration=1)
        expected=indexed_from_mat(f["tracks"][i],4)
        @test strict_indexed_equal(actual,expected)
        @test partition_equal(actual,expected)
        verified["Regular 4D"]+=1
    end
    f=matread(joinpath(ROOT,"test","fixtures","llc4d.mat"))
    topology=LLCTopology(f["seamEdges"],(3,2,2))
    for i in eachindex(f["masks"])
        actual,_=track_mhw_4d_llc(f["masks"][i],topology;min_duration=1)
        expected=indexed_from_mat(f["tracks"][i],5)
        @test strict_indexed_equal(actual,expected)
        @test partition_equal(actual,expected)
        verified["LLC 4D"]+=1
    end
end
names=["Overlap 3D","Regular 4D","LLC 4D"]
fig=Figure(size=(760,380))
ax=Axis(fig[1,1],title="Exact matches with MATLAB",xticks=(1:3,names),ylabel="Passed cases")
barplot!(ax,1:3,[verified[n] for n in names];color=[:royalblue,:darkorange,:seagreen])
emit_figure(fig,"06_validation_cases")
# %% [markdown]
# ## Recorded full real-data timings
# Read `validation/reports/real_metrics.txt` rather than rerunning the MATLAB reference inside this notebook. Notebook 02 contains the latest Julia remeasurement.
# Both timings use the same positive mask and nums=4 overlap algorithm. Julia ARM64 and MATLAB x86_64 environments differ; these are local measurements, not a universal speedup claim.
# Cumulative allocation is not peak memory. Maximum RSS describes the whole validation process, including loading, compilation, and result comparison.
# %%
metricsfile=joinpath(ROOT,"validation","reports","real_metrics.txt")
if isfile(metricsfile)
    metrics=read_metrics(metricsfile)
    @test metrics["strict_fields_equal"]=="true"
    @test metrics["event_partition_equal"]=="true"
    julia_seconds=parse(Float64,metrics["seconds"])
    matlab_seconds=parse(Float64,metrics["matlab_seconds"])
    println("Recorded real-data metrics: ",metrics)
    fig=Figure(size=(1100,390))
    ax=Axis(fig[1,1],title="(a) Full record runtime",xticks=(1:2,["Julia ARM64","MATLAB x86_64"]),ylabel="Seconds (log scale)",yscale=log10)
    scatter!(ax,[1,2],[julia_seconds,matlab_seconds];color=[:royalblue,:darkorange],markersize=20)
    text!(ax,[1,2],[julia_seconds,matlab_seconds];text=[@sprintf("%.2f s",julia_seconds),@sprintf("%.2f s",matlab_seconds)],offset=(0,15),align=(:center,:bottom))
    xlims!(ax,0.5,2.5); ylims!(ax,1,5000)
    ax2=Axis(fig[1,2],title="(b) Daily coverage",xlabel="Day",ylabel="Retained cells")
    study=load_test_data(get(ENV,"MHW_DATA_DIR",ROOT);binary_rule=:positive)
    _,audit=track_mhw_3d(study.mask,study.lon,study.lat,4;return_audit=true)
    @test audit[:,1]==audit[:,2] && all(iszero,audit[:,3:6])
    gridlines!(ax2)
    lines!(ax2,audit[:,1];color="#0072BD",linewidth=2.6)
    println("Cumulative Julia allocations in the recorded run (bytes) ",metrics["allocated_bytes"])
    emit_figure(fig,"06_recorded_real_performance")
else
    println("NOT RUN: original full-data performance metrics are not present. See docs/performance.md.")
end
# %% [markdown]
# ## Synthetic four-dimensional measurements in this environment
# Use the same fixed random seed, dimensions, and sparse sampling as the standalone benchmark. Measure after warmup; current values may differ from the report's recorded run.
# The workloads differ, so side-by-side plots report measurements rather than rank the algorithms. min_duration=1.
# %%
rng=MersenneTwister(20261008)
regular=rand(rng,60,30,5,12).<0.02
topology=load_seam_edges()
dims=(topology.grid_size...,3,12)
sparse=SparseMask(dims,rand(rng,1:prod(dims),5000))
jobs=[()->track_mhw_4d_lonlat(regular;min_duration=1),
      ()->track_mhw_4d_llc(sparse,topology;min_duration=1)]
measurements=map(jobs) do job
    job(); GC.gc(); m=@timed job()
    (seconds=m.time,bytes=m.bytes,tracks=length(m.value[1]))
end
println("Regular shape: ",size(regular)," | LLC logical shape: ",dims)
println("Current warm measurements: ",measurements)
fig=Figure(size=(1000,380))
names=["Regular 4D\n60×30×5×12","Sparse LLC90\n90×90×13×3×12"]
ax=Axis(fig[1,1],title="(a) Runtime",xticks=(1:2,names),ylabel="Milliseconds")
barplot!(ax,1:2,1000 .* getproperty.(measurements,:seconds);color=[:royalblue,:seagreen],strokecolor=:black,strokewidth=1.4)
ax2=Axis(fig[1,2],title="(b) Memory allocated",xticks=(1:2,names),ylabel="MiB")
barplot!(ax2,1:2,getproperty.(measurements,:bytes)./2.0^20;color=[:royalblue,:seagreen],strokecolor=:black,strokewidth=1.4)
emit_figure(fig,"06_current_4d_performance")
# %% [markdown]
# ## Validation scope
# - Standard package tests, full real three-dimensional field comparisons, exhaustive actual LLC seam tests, and auxiliary numeric checks have been executed.
# - The paired direct-connectivity implementations are tested in notebook 08.
# - Notebook 10 replays compact archived 4-D examples. The checks cover these two events, without extrapolating to the whole archive.
# - Arbitrary cocircular points are not guaranteed to select the same Delaunay diagonal across library versions; tested spn samples passed.
# - Run the full suite from the root with `julia --project=. -e 'using Pkg; Pkg.test()'`; figures do not replace automated tests.
# Further details: `docs/validation_report.md`, `docs/performance.md`.
