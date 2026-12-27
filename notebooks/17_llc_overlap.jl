# %% [markdown]
# # 17 · Following a subsurface heatwave across LLC tiles
#
# How does the track change when we disconnect neighboring tiles? Use the North Atlantic ECCOv4r4 mask from 2–26 March 1995. Compare direct connectivity with daily volume overlap, then switch off the seam table and measure the change.
#
# The input contains four selected events from Example 14. Run the steps in order from the repository root. All data are bundled.
#
# ## 1. Set up the session
#
# Load the tracking and plotting functions. The two maps use the same coordinates and date.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
include(joinpath(ROOT,"notebooks","case_plots.jl"))
# %% [markdown]
# ## 2. Read the occupied cells
#
# Keep all 13 tiles in their native orientation. Use the saved positions to construct a binary mask, without regridding or smoothing. Leave the archived labels out of both trackers. Each occupied index represents one cell at one depth on one day.
# %%
f = matread(joinpath(ROOT,"data","cases","llc.mat"))
dims = Tuple(Int.(vec(f["dims"])))
idx = Int.(vec(f["indices"]))
@test issorted(idx) && allunique(idx) && length(idx)==3057
mask = SparseMask(dims,idx)
cells = CartesianIndices(dims)[idx]
z = getindex.(cells,length(dims)-1)
day = getindex.(cells,length(dims))
tile = getindex.(cells,3)
x = vec(f["lon"])
y, depth = vec(f["lat"]), vec(f["depth"])
dates = Date(f["start"]) .+ Day.(0:dims[end]-1)
println(dims,"   ",length(idx)," voxel-days")
# %% [markdown]
# ## 3. Compare two tracking rules
#
# Join contacts across LLC tiles before applying the daily size filter. Direct connectivity follows any connected path. Daily overlap links consecutive volumes when their shared voxels cover at least half of the smaller footprint. First lower the daily minimum to one voxel to keep the full mask. Then restore the default of 125. All runs require five days.
#
# Expect 4 connected events and 7 overlap tracks. The default size filter leaves one track with 2,131 voxel-days.
# %%
edges = load_seam_edges()
direct, _ = track_mhw_4d_llc(mask,edges)
tracks, info = track_mhw_4d_overlap_llc(mask,edges; min_voxels=1)
filtered, _ = track_mhw_4d_overlap_llc(mask,edges)
@test (length(direct),length(tracks),length(filtered)) == (4,7,1)
@test sum(only(filtered).nvoxels)==2131
@test info.daily[:,1]==info.daily[:,2]
for group in (direct,tracks,filtered)
    println("Tracks = ",length(group),", voxel-days = ",sum(t->sum(t.nvoxels),group))
end
# %% [markdown]
# ## 4. Identify the tracks inside the largest connected event
#
# Assign every input index to exactly one event under each method. Select the largest connected event and rank the overlap tracks inside it by total voxel-days. The three tracks contain 1,437, 1,050 and 320 voxel-days. Trace each track across the whole window and check that it stays inside that event.
# %%
owner = zeros(Int,length(idx),2)
for (col,group) in enumerate((direct,tracks)), (k,t) in enumerate(group)
    ids = Int.(vcat(t.idx5...))
    pos = searchsortedfirst.(Ref(idx),ids)
    @test idx[pos]==ids && allunique(pos) && all(iszero,owner[pos,col])
    owner[pos,col] .= k
end
@test all(>(0),owner)
big = argmax([sum(t.nvoxels) for t in direct])
inside = owner[:,1].==big
order = sort(unique(owner[inside,2]); by=k->sum(tracks[k].nvoxels),rev=true)
lookup = Dict(k=>r for (r,k) in enumerate(order))
ranked = [get(lookup,v,0) for v in owner[:,2]]
@test (ranked.>0)==inside && count(inside)==2807
sizes = [count(==(r),ranked) for r in eachindex(order)]
@test sizes==[1437,1050,320]
println(sizes," voxel-days")
# %% [markdown]
# ## 5. Map the same depth on the same day
#
# On 13 March 1995 the layer centered at 814.47 m contains 68 cells in the largest event. The left panel uses one color for the connected event. On the right, teal marks the largest overlap track and orange the second largest. The third track lies outside this layer. The dashed line marks the local boundary between tiles 11 and 3. The four orange cells west of the line lie on tile 11. Each symbol marks a native cell center.
# %%
shown = inside .& (day.==12) .& (z.==4)
@test count(shown)==68 && sort(unique(ranked[shown]))==[1,2]
@test dates[12]==Date("1995-03-13")
fig = Figure(size=(1120,475))
for (col,title) in enumerate(["Direct connectivity","Daily overlap"])
    ax = Axis(fig[1,col]; title=panel(col,title))
    geographic!(ax,-38:2:-28,26:2:34; col=col)
    limits!(ax,-39.6,-27.3,25.4,34.6)
    vlines!(ax,[-38]; color=:black,linestyle=:dash,linewidth=2)
    colors = col==1 ? case_colors[3] : case_colors[ranked[shown]]
    scatter!(ax,x[shown],y[shown]; color=colors,marker=:circle,markersize=23)
end
emit_figure(fig,"17_llc_maps")
# %% [markdown]
# ## 6. Disable the seams and trace the crossing
#
# Identify the track that occupies both tiles. Then repeat daily overlap with an empty seam table. The same 3,057 voxel-days now form eight tracks. Compare index sets even when track IDs change. Check how many records of the original crossing end up in each new track.
# %%
crossing = ranked.==2
@test sort(unique(tile[crossing]))==[3,11]
@test count(crossing .& (tile.==11))==30
isolated, _ = track_mhw_4d_overlap_llc(mask,zeros(Int,0,2); min_voxels=1)
groups = event_partition(isolated)
@test length(groups)==8 && sort(vcat(groups...))==idx
shared = [length(intersect(idx[crossing],g)) for g in groups]
@test sort(filter(>(0),shared))==[30,1020]
println("Track sizes without seams ",sort(length.(groups)))
# %% [markdown]
# ## 7. Follow the tracks through March
#
# Count the occupied voxels of all three overlap tracks on each day. The right panel isolates the tile 11 contribution to the orange track. That contribution peaks at only four cells. Empty days count as zero. Counts give equal weight to every voxel regardless of its physical volume.
# %%
days = 1:length(dates)
counts = [count((day.==d) .& (ranked.==r)) for d in days,r in 1:3]
west = [count((day.==d) .& crossing .& (tile.==11)) for d in days]
@test vec(sum(counts;dims=1))==sizes
@test sum(west)==30 && maximum(west)==4 && findall(>(0),west)==6:16
fig = Figure(size=(1120,440))
a = Axis(fig[1,1]; title="(a) Daily track sizes", ylabel="Voxels",
    xticks=dayticks(dates), ygridvisible=true)
for r in 1:3
    lines!(a,days,counts[:,r]; color=case_colors[[1,2,5][r]], linewidth=3.5,
        label="Track $r")
end
axislegend(a; position=:rt, labelsize=16)
b = Axis(fig[1,2]; title="(b) Track 2 on tile 11", xticks=dayticks(dates),
    yticks=0:4,ygridvisible=true)
barplot!(b,days,west; color=case_colors[2])
limits!(a,0,26,0,100)
limits!(b,0,26,0,4.5)
emit_figure(fig,"17_llc_history")
# %% [markdown]
# ## What to look for
#
# The orange track spans 4–22 March and occupies both tiles from 7 to 17 March. Its 1,050 voxel-days include 1,020 on tile 3 and 30 on tile 11. Disabling the seam also changes how neighboring voxels are assigned during mergers. The results describe these selected records only. The tracking input contains no information about events omitted from the excerpt.
#
# ## Watch the event in three dimensions
#
# Follow the largest connected event from 2 to 23 March. Watch the orange track cross the dashed boundary at 38°W from 7 to 17 March. On 13 March the purple track occupies six columns at depth. Only three are visible in purple from above.
#
# ![Three North Atlantic histories share one connected event, with the orange track extending onto tile 11.](animations/17_llc_overlap.gif)
#
# Both panels show the same occupied cells each day. Blue marks one connected event. Colors on the right follow individual overlap tracks. The top plane shows the shallowest occupied cell in each column.
