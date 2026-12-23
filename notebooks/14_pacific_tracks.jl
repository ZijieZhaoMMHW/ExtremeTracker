# %% [markdown]
# # 14 · How many tracks occupy the same Pacific mask?
# Compare 61 days of surface data from 1 May through 30 June 1997. The half-degree ECCO field was smoothed with a 3° window before the historical labels were stored. We recover binary presence from those labels and run the two trackers afresh. In MATLAB run `example_pacific`.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
include(joinpath(ROOT,"notebooks","case_plots.jl"))
include(joinpath(ROOT,"examples","example_pacific.jl"))
p=example_pacific()
dates=case_dates(p)
@test length(dates)==61 && last(dates)==Date(1997,6,30)
@test all(iszero,p.mask[[1,end],:,:])
println("Active cell-days ",count(p.mask),". First and last longitude columns are inactive.")
# %% [markdown]
# ## Follow three dates under two definitions
# The two inactive columns keep the crop edges separate. Daily overlap links patches when the shared area reaches half the size of the smaller patch. Direct tracking allows paths through all 26 neighbors in space and time. Both retain tracks lasting at least five days. IDs and colors are local to each row.
# %%
fig=Figure(size=(1190,650))
for (row,(name,M)) in enumerate([("Overlap",p.byday),("Direct",p.bypath)])
    for (col,d) in enumerate([1,40,61])
        ax=Axis(fig[row,col];title="$name   ·   $(shortday(dates[d]))",
            xlabel="Longitude (°E)",ylabel=col==1 ? "Latitude (°N)" : "")
        identities!(ax,p.lon[2:end-1].-360,p.lat,M[2:end-1,:,d],Int(maximum(M)))
    end
end
heading(fig,"Eastern tropical Pacific  /  May–June 1997","Colors follow a single identity across dates within a row. Pale cells have no retained track. The maps omit both guard columns.")
emit_figure(fig,"14_pacific_identities")
# %% [markdown]
# ## Trace the overlap tracks inside each direct component
# Each retained overlap trajectory in this crop fits inside one direct component. Measure that relationship by looking up every voxel of each track. The horizontal bars use the first and last days observed in the crop. A triangle marks a recorded split.
# %%
@test all(k->only(unique(p.bypath[p.byday.==k]))==p.parent[k], eachindex(p.overlap))
parent_counts=[count(==(k),p.parent) for k in eachindex(p.direct)]
println("Overlap identities per direct component ",parent_counts)
fig=Figure(size=(1060,590))
ax=Axis(fig[1,1],ylabel="Overlap track ID",yticks=1:length(p.overlap),yreversed=true,
    xlabel="Date in 1997",xticks=dayticks(dates),xgridvisible=true)
for (i,t) in enumerate(p.overlap)
    lines!(ax,[first(t.day),last(t.day)],[i,i];color=case_colors[p.parent[i]],linewidth=8)
    isempty(t.split_day) || scatter!(ax,t.split_day,fill(i,length(t.split_day));marker=:utriangle,color=ink,markersize=11)
end
Legend(fig[1,2],[PolyElement(color=case_colors[k]) for k in eachindex(p.direct)],
    ["Direct $k" for k in eachindex(p.direct)];framevisible=false)
heading(fig,"$(length(p.overlap)) overlap tracks inside $(length(p.direct)) direct components","Triangles mark recorded splits. A bar touching either end can continue outside this time window.")
emit_figure(fig,"14_pacific_lifetimes")
# %% [markdown]
# ## Separate ownership from filtering
# Audit columns 1 and 2 count expected and assigned cells before the duration filter. Columns 3–6 count within-track duplicates, cross-track duplicates, missing cells and outside cells. A shorter retained footprint after the five-day filter is expected.
# %%
@test p.audit[:,1]==p.audit[:,2]==vec(sum(p.mask;dims=(1,2)))
@test all(iszero,p.audit[:,3:6])
for (name,z) in [("Daily overlap",p.byday),("26 neighbors",p.bypath)]
    println(name," removed ",count(p.mask)-count(>(0),z)," cell-days after duration filtering")
end
@test partition_equal(p.axial,p.direct)
println("The 6- and 26-neighbor partitions coincide in this window. Compare notebook 08 for a diagonal-only path.")
# %% [markdown]
# ## Reproduce the MATLAB result
# Cropping changes available paths and censors lifetimes. These are local counts for this input. They cannot be used as full Pacific event counts.
# %%
ref=refcase("pacific")
@test strict_overlap_equal(p.overlap,overlap_from_mat(ref["overlap"]))
@test strict_indexed_equal(p.direct,indexed_from_mat(ref["direct"],3))
@test strict_indexed_equal(p.axial,indexed_from_mat(ref["axial"],3))
@test p.audit==ref["audit"]
