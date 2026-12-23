# %% [markdown]
# # 14 · How do 19 tracks fit inside six connected events?
#
# Compare daily overlap with direct connectivity in the eastern tropical Pacific from 1 May to 30 June 1997. Start with the same 61 daily masks and follow each occupied cell through the two calculations.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
include(joinpath(ROOT,"notebooks","case_plots.jl"))
# %% [markdown]
# ## 2. Read the mask and isolate the regional boundaries
#
# The half-degree crop spans 135°W to 75°W. Both trackers wrap longitude. Add an inactive column at each end to prevent false connections across the crop. Subtract one from padded longitude indices when returning to the original grid.
# %%
f = matread(joinpath(ROOT, "data", "cases", "pacific.mat"))
x, lat = vec(f["lon"]), vec(f["lat"])
# Inactive columns separate the edges of a regional crop on a periodic axis.
lon = [first(x)-0.5; x; last(x)+0.5]
mask = falses(length(lon), length(lat), size(f["mask"], 3))
mask[2:end-1,:,:] .= f["mask"]
dates = Date(f["start"]) .+ Day.(0:60)
println(count(mask)," cell-days")
# %% [markdown]
# ## 3. Run the three tracking rules
#
# Keep initial patches of at least one cell and require five occupied days. Daily overlap preserves 19 histories. Six and 26 neighbors each give six events. Run one extra search with a one-day minimum to count all ten components.
# %%
overlap, audit = track_mhw_3d(mask, lon, lat, 1; return_audit=true)
axial, _ = track_mhw_3d_connected(mask; connectivity=6)
direct, info = track_mhw_3d_connected(mask; connectivity=26)
allpaths, _ = track_mhw_3d_connected(mask; min_duration=1)
println(length.((overlap,axial,direct,allpaths)))
# %% [markdown]
# ## 4. Assign a track ID to each cell and day
#
# For overlap, pair each track’s longitude and latitude indices on each day. For connectivity, use the linear indices directly. Verify the retained footprints before comparing event IDs.
# %%
byday = labels(overlap,size(mask))
bypath = labels(direct,size(mask))
@test (labels(allpaths,size(mask)).>0)==mask
@test (byday.>0)==(bypath.>0)
parent = [only(unique(bypath[byday .== k])) for k in eachindex(overlap)]
@test all(>(0),parent)
p = (;lon,lat,overlap,axial,direct,mask,byday,bypath,parent,audit);
# %% [markdown]
# ## 5. Compare identities on three dates
#
# Read across each row, then compare the two maps for 9 June. Several neighboring patches in the top row belong to one teal event below. Colors identify tracks within each row.
# %%
fig=Figure(size=(1120,590))
for (row,(name,M)) in enumerate([("Overlap",p.byday),("Direct",p.bypath)])
    for (col,d) in enumerate([1,40,61])
        ax=Axis(fig[row,col];title=panel(3*(row-1)+col,"$name, $(shortday(dates[d]))"),
            xlabel="Longitude (°E)",ylabel=col==1 ? "Latitude (°N)" : "")
        geographic!(ax,-130:15:-85,-15:5:15;row,col,nrows=2)
        n = Int(maximum(M))
        heatmap!(ax,lon[2:end-1].-360,lat,M[2:end-1,:,d];
            colormap=Makie.Categorical([sea;case_colors[1:n]]),colorrange=(-0.5,n+0.5))
    end
end
emit_figure(fig,"14_pacific_identities")
# %% [markdown]
# ## 6. Link each overlap history to its connected event
#
# Look up the connected label at every occupied position of each overlap track. Each history must have one owner. The line color gives this owner and triangles mark recorded split days.
# %%
@test all(k->only(unique(p.bypath[p.byday.==k]))==p.parent[k], eachindex(p.overlap))
parent_counts=[count(==(k),p.parent) for k in eachindex(p.direct)]
println("Overlap identities per direct component ",parent_counts)
fig=Figure(size=(1050,610))
ax=Axis(fig[1,1],title="Overlap tracks by connected component",ylabel="Overlap track ID",yticks=1:length(p.overlap),yreversed=true,
    xlabel="Date in 1997",xticks=dayticks(dates),xgridvisible=true)
for (i,t) in enumerate(p.overlap)
    lines!(ax,[first(t.day),last(t.day)],[i,i];color=case_colors[p.parent[i]],linewidth=11)
    isempty(t.split_day) || scatter!(ax,t.split_day,fill(i,length(t.split_day));marker=:utriangle,color=ink,markersize=16)
end
Legend(fig[1,2],[PolyElement(color=case_colors[k]) for k in eachindex(p.direct)],
    ["Direct $k" for k in eachindex(p.direct)];framevisible=true)
emit_figure(fig,"14_pacific_lifetimes")
# %% [markdown]
# ## 7. Check the daily assignment and saved results
#
# The first two audit columns must agree. Columns 3–6 check for duplicates, missing and outside cells. Validate the histories and indexed tracks against the stored reference.
# %%
@test p.audit[:,1]==p.audit[:,2]==vec(sum(p.mask;dims=(1,2)))
@test all(iszero,p.audit[:,3:6])
for (name,z) in [("Daily overlap",p.byday),("26 neighbors",p.bypath)]
    println(name," removed ",count(p.mask)-count(>(0),z)," cell-days after duration filtering")
end
@test partition_equal(p.axial,p.direct)
println("The 6- and 26-neighbor partitions coincide in this window. Compare notebook 08 for a diagonal-only path.")
ref=refcase("pacific")
@test strict_overlap_equal(p.overlap,overlap_from_mat(ref["overlap"]))
@test strict_indexed_equal(p.direct,indexed_from_mat(ref["direct"],3))
@test strict_indexed_equal(p.axial,indexed_from_mat(ref["axial"],3))
@test p.audit==ref["audit"]
# %% [markdown]
# ## What to look for
#
# Both definitions retain 199,070 of 199,131 cell-days. The six connected groups contain 13, 1, 2, 1, 1 and 1 overlap tracks. The crop limits both paths and lifetimes. These counts describe only the selected window.
