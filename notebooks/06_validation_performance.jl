# %% [markdown]
# # 06 · Where did the missing cell-days go?
#
# Audit the 61-day Pacific record before and after the duration filter. Then check three sets of saved tracks and separate recorded performance measurements from a local timing exercise.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## 2. Read the Pacific mask and isolate the edges
#
# Add two inactive longitude columns. Use one cell as the minimum patch size so every active position enters the ownership check.
# %%
f = matread(joinpath(ROOT,"data","cases","pacific.mat"))
x,lat = vec(f["lon"]),vec(f["lat"])
lon = [first(x)-0.5; x; last(x)+0.5]
mask = falses(length(lon),length(lat),size(f["mask"],3))
mask[2:end-1,:,:] .= f["mask"]
println(count(mask)," active cell-days")
# %% [markdown]
# ## 3. Compare assigned and retained cells
#
# Columns 1 and 2 count eligible and assigned cells before filtering. Columns 3–6 count duplicate, missing and outside assignments. Column 7 counts active tracks. Sum the daily sizes of the returned tracks separately to measure the effect of the five-day minimum.
# %%
tracks,audit = track_mhw_3d(mask,lon,lat,1;return_audit=true)
@test audit[:,1]==audit[:,2]==vec(sum(mask;dims=(1,2)))
@test all(iszero,audit[:,3:6])
retained = zeros(Int,size(mask,3))
for tr in tracks, (j,d) in enumerate(tr.day)
    retained[d] += length(tr.xloc[j])
end
removed = audit[:,1] .- retained
@test all(>=(0),removed) && sum(removed)==61
@test audit==matread(joinpath(ROOT,"test","fixtures","case_pacific.mat"))["audit"]
println((count(mask),sum(retained),sum(removed)))
# %% [markdown]
# ## 4. Plot the effect of the duration filter
#
# Of 199,131 assigned cell-days, 199,070 remain. The orange bars sum to 61 cell-days in short tracks. The vertical scales differ so the small daily losses are visible.
# %%
fig = Figure(size=(1190,420))
ticks = ([1,16,32,47,61],["1 May","16 May","1 Jun","16 Jun","30 Jun"])
ax = Axis(fig[1,1],title="(a) Assigned before filtering",xticks=ticks,ylabel="Grid cells")
lines!(ax,1:61,audit[:,1];color="#0072BD",linewidth=3)
ax2 = Axis(fig[1,2],title="(b) Removed by duration",xticks=ticks,ylabel="Grid cells")
barplot!(ax2,1:61,removed;color="#D95319",strokecolor=:black,strokewidth=1)
for a in (ax,ax2)
    xlims!(a,-2,64)
    gridlines!(a)
end
emit_figure(fig,"06_pacific_audit")
# %% [markdown]
# ## 5. Recompute the reference cases
#
# Check all track fields for overlap, regular 4-D and tiled 4-D masks. A matching total alone would miss an incorrectly assigned cell. Count a case only after its assertions pass. The three bars should reach 19, 8 and 5 cases.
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
ax=Axis(fig[1,1],title="Exact matches with stored tracks",xticks=(1:3,names),ylabel="Passed cases")
barplot!(ax,1:3,[verified[n] for n in names];color=[:royalblue,:darkorange,:seagreen])
emit_figure(fig,"06_validation_cases")
# %% [markdown]
# ## 6. Read the recorded 731-day timings
#
# Use the bundled validation report for the full surface calculation with a four-cell minimum. Both implementations returned 4,277 tracks. The recorded times reflect different processor architectures and environments. They cannot establish a general speed ratio.
# %%
metrics = read_metrics(joinpath(ROOT,"validation","reports","real_metrics.txt"))
@test metrics["strict_fields_equal"]=="true" && metrics["event_partition_equal"]=="true"
runtime = parse.(Float64,[metrics["seconds"],metrics["matlab_seconds"]])
total = parse.(Int,[metrics["tracks_julia"],metrics["tracks_matlab"]])
@test total==[4277,4277]
names = ["Julia ARM64","MATLAB x86_64"]
fig = Figure(size=(1050,385))
for (j,(label,values,unit)) in enumerate([("Full record runtime",runtime,"Seconds"),("Retained tracks",total,"Events")])
    ax = Axis(fig[1,j],title=panel(j,label),xticks=(1:2,names),ylabel=unit)
    barplot!(ax,1:2,values;color=[:royalblue,:darkorange])
    ylims!(ax,0,maximum(values)*1.22)
    text!(ax,[1,2],values;text=string.(round.(values;digits=2)),offset=(0,6),align=(:center,:bottom))
end
emit_figure(fig,"06_recorded_real_performance")
# %% [markdown]
# ## 7. Time the same two 4-D reconstructions locally
#
# Use the archived masks from examples 15 and 16. Warm up each function, then time a second call with the mask already in memory. The first panel varies by machine and language. The second panel must show three and four events. These workloads differ in shape and storage.
# %%
fields = [matread(joinpath(ROOT,"data","cases",name*".mat")) for name in ("dateline","llc")]
masks = [SparseMask(Tuple(Int.(vec(f["dims"]))),Int.(vec(f["indices"]))) for f in fields]
seams = load_seam_edges()
jobs = [()->track_mhw_4d_lonlat(masks[1]), ()->track_mhw_4d_llc(masks[2],seams)]
measures = map(jobs) do job
    job()
    m = @timed job()
    (ms=1000*m.time,tracks=length(m.value[1]),bytes=m.bytes)
end
println(measures)
counts = getproperty.(measures,:tracks)
@test counts == [3,4]
fig = Figure(size=(1000,385))
for (j,(name,values,unit)) in enumerate([("Local runtime",getproperty.(measures,:ms),"Milliseconds"),("Recovered events",counts,"Events")])
    ax = Axis(fig[1,j],title=panel(j,name),xticks=(1:2,["Regular 4D","LLC90"]),ylabel=unit)
    barplot!(ax,1:2,values;color=[:royalblue,:seagreen])
    ylims!(ax,0,maximum(values)*1.1)
end
emit_figure(fig,"06_current_4d_performance")
# %% [markdown]
# ## What to look for
#
# The Pacific discrepancy appears only after duration filtering. Counts and membership are reproducible checks. Elapsed time is a local measurement. The full test suite and standalone benchmarks are documented in the validation and performance guides.
