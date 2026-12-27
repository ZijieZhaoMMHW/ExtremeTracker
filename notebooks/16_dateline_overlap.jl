# %% [markdown]
# # 16 · Two tracks inside one Southern Ocean event
#
# Can two subsurface heatwaves touch and still have separate histories? Compare direct connectivity and daily volume overlap across 180° from 17 July to 4 August 1995. Follow the largest connected event through a horizontal layer and a vertical section.
#
# The ECCOv4r4 mask contains three selected events from Example 13. Run the steps in order from the repository root. All data are bundled.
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
# Keep the full 720-column longitude axis. Use the saved positions to construct a binary mask without smoothing. Convert longitude to 0–360° only for display. Leave the archived labels out of both trackers. Each occupied index represents one cell at one depth on one day.
# %%
f = matread(joinpath(ROOT,"data","cases","dateline.mat"))
dims = Tuple(Int.(vec(f["dims"])))
idx = Int.(vec(f["indices"]))
@test issorted(idx) && allunique(idx) && length(idx)==9937
mask = SparseMask(dims,idx)
cells = CartesianIndices(dims)[idx]
z = getindex.(cells,length(dims)-1)
day = getindex.(cells,length(dims))
x = mod.(vec(f["lon"]),360)
i = getindex.(cells,1)
y, depth = vec(f["lat"]), vec(f["depth"])
dates = Date(f["start"]) .+ Day.(0:dims[end]-1)
println(dims,"   ",length(idx)," voxel-days")
# %% [markdown]
# ## 3. Compare two tracking rules
#
# Enable periodic longitude explicitly for the overlap tracker. Its default is bounded longitude. Direct connectivity follows any connected path. Daily overlap links consecutive volumes when their shared voxels cover at least half of the smaller footprint. First lower the daily minimum to one voxel to keep the full mask. Then restore the default of 125. All runs require five days.
#
# Expect 3 connected events and 4 overlap tracks. The default size filter leaves one track with 8,764 voxel-days.
# %%
direct, _ = track_mhw_4d_lonlat(mask)
tracks, info = track_mhw_4d_overlap(mask; periodic_lon=true,min_voxels=1)
filtered, _ = track_mhw_4d_overlap(mask; periodic_lon=true)
@test (length(direct),length(tracks),length(filtered)) == (3,4,1)
@test sum(only(filtered).nvoxels)==8764
@test info.daily[:,1]==info.daily[:,2]
for group in (direct,tracks,filtered)
    println("Tracks = ",length(group),", voxel-days = ",sum(t->sum(t.nvoxels),group))
end
# %% [markdown]
# ## 4. Identify the tracks inside the largest connected event
#
# Assign every input index to exactly one event under each method. Select the largest connected event and rank the overlap tracks inside it by total voxel-days. The two tracks contain 5,766 and 3,038 voxel-days. Trace each track across the whole window and check that it stays inside that event.
# %%
owner = zeros(Int,length(idx),2)
for (col,group) in enumerate((direct,tracks)), (k,t) in enumerate(group)
    ids = Int.(vcat(t.idx4...))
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
@test (ranked.>0)==inside && count(inside)==8804
sizes = [count(==(r),ranked) for r in eachindex(order)]
@test sizes==[5766,3038]
println(sizes," voxel-days")
# %% [markdown]
# ## 5. Map the same depth on the same day
#
# On 28 July 1995 the layer centered at 95.10 m contains 72 cells in the largest event. The left panel uses one color for the connected event. On the right, teal marks the largest overlap track and orange the second largest. The dashed line marks 180°. The two tracks touch at this depth. Each square marks a half-degree cell center.
# %%
shown = inside .& (day.==12) .& (z.==10)
@test count(shown)==72 && sort(unique(ranked[shown]))==[1,2]
@test dates[12]==Date("1995-07-28")
fig = Figure(size=(1120,490))
for (col,title) in enumerate(["Direct connectivity","Daily overlap"])
    ax = Axis(fig[1,col]; title=panel(col,title))
    geographic!(ax,176:2:184,-62:1:-59; col=col)
    limits!(ax,175.5,184.5,-62.4,-58.6)
    vlines!(ax,[180]; color=:black,linestyle=:dash,linewidth=2)
    colors = col==1 ? case_colors[3] : case_colors[ranked[shown]]
    scatter!(ax,x[shown],y[shown]; color=colors,marker=:rect,markersize=26)
end
emit_figure(fig,"16_dateline_maps")
# %% [markdown]
# ## 6. Follow the two tracks below the surface
#
# Cut through 60.75°S on 28 July. The vertical section shows how the teal and orange tracks occupy different depths within the same connected event. The right panel counts their voxels across all latitudes and layers. Depth increases downward. A voxel count gives equal weight to cells with different layer thicknesses.
# %%
section_mask = inside .& (day.==12) .& (y.== -60.75)
days = 1:length(dates)
counts = [count((day.==d) .& (ranked.==r)) for d in days,r in 1:2]
@test vec(sum(counts;dims=1))==sizes && sum(counts[12,:])==1100
fig = Figure(size=(1120,470))
a = Axis(fig[1,1]; title="(a) Section at 60.75°S", yreversed=true,
    ylabel="Depth (m)",xticks=(176:2:184,[degree_label(t,true) for t in 176:2:184]))
limits!(a,175.5,184.5,185,-5)
a.yticks = 0:40:160
vlines!(a,[180]; linestyle=:dash,color=:black,linewidth=2)
scatter!(a,x[section_mask],depth[z[section_mask]]; marker=:rect,
    color=case_colors[ranked[section_mask]], markersize=17)
b = Axis(fig[1,2]; title="(b) Daily track sizes",ylabel="Voxels",
    xticks=([1,6,10,15,19],shortday.(dates[[1,6,10,15,19]])),ygridvisible=true)
for r in 1:2
    lines!(b,days,counts[:,r]; color=case_colors[r],linewidth=3.5,label="Track $r")
end
limits!(b,0,20,0,800)
axislegend(b; position=:lt,labelsize=17)
emit_figure(fig,"16_dateline_depth")
# %% [markdown]
# ## 7. Check the first day and the size threshold
#
# The two tracks begin on 22 July with 32 and 8 voxels. Both fall below the default 125-voxel threshold that day. Compare all four complete track memberships with the independent reference labels, allowing IDs to differ.
# %%
@test counts[6,:]==[32,8] && dates[6]==Date(1995,7,22)
ref = matread(joinpath(ROOT,"test","fixtures","sun_overlap_4d.mat"))
group = vec(ref["case1"])
@test event_partition(tracks)==sort([idx[group.==k] for k in unique(group)])
println("All four reference memberships match.")
# %% [markdown]
# ## What to look for
#
# Both methods retain all 9,937 voxel-days when the daily minimum is one. Within the largest event, the two overlap tracks preserve separate identities through contact. With the default daily minimum the small initial objects disappear and the tracker returns one 8,764-voxel-day track. The size filter can change the history of a large event. These results apply to the selected records in this window.
#
# ## Watch the event in three dimensions
#
# Follow the largest connected event from 22 July to 4 August. On 28 July the two tracks touch near 95 m. That day all 372 orange voxels lie beneath teal cells. The top view alone hides the entire orange track. The dashed line marks 180°.
#
# ![One blue Southern Ocean event separates into teal and orange histories at different depths.](animations/16_dateline_overlap.gif)
#
# Both panels show the same occupied cells each day. Blue marks one connected event. Colors on the right follow individual overlap tracks. The top plane shows the shallowest occupied cell in each column.
