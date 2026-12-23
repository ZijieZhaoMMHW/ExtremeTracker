# %% [markdown]
# # 15 · Does moving the longitude seam change a track?
#
# Recover three selected Southern Ocean events in an ECCOv4r4 window from 17 July to 4 August 1995. Keep all 720 longitude columns and the original half-degree spacing.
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
# ## 2. Read the occupied cells
#
# Use only the dimensions and occupied indices to form the input mask. Reserve the archived group labels for the final check. The longitude and latitude vectors contain the coordinates of occupied cells in index order.
# %%
grid = "dateline"
f = matread(joinpath(ROOT,"data","cases",grid*".mat"))
dims = Tuple(Int.(vec(f["dims"])))
idx = Int.(vec(f["indices"]))
@test issorted(idx) && allunique(idx)
mask = SparseMask(dims,idx)
lon,lat,depth = vec(f["lon"]),vec(f["lat"]),vec(f["depth"])
println(dims," with ",length(idx)," occupied cells")
# %% [markdown]
# ## 3. Track the combined mask
#
# Join the first and last longitude columns after the bounded search. Five fragments become three events containing 9,937 occupied positions.
# %%
tracks,info = track_mhw_4d_lonlat(mask)
before = info.n_components_before_periodic_union
@test (before,length(tracks),length(idx)) == (5,3,9937)
println(before," fragments, ",length(tracks)," tracks")
# %% [markdown]
# ## 4. Recover the label, layer and date of every occupied cell
#
# Match the tracker’s daily index lists to the original indices. A complete reconstruction assigns every occupied position exactly once.
# %%
predicted = zeros(Int,length(idx))
for (k,tr) in enumerate(tracks), group in tr.indices
    loc = searchsortedfirst.(Ref(idx),Int.(group))
    @test idx[loc]==group && all(iszero,predicted[loc])
    predicted[loc] .= k
end
@test all(>(0),predicted)
cells = CartesianIndices(dims)[idx]
z,day = getindex.(cells,length(dims)-1),getindex.(cells,length(dims))
v = (;grid,dims,idx,mask,tracks,info,before,predicted,cells,z,day,lon,lat,depth,start=f["start"]);
# %% [markdown]
# ## 5. Map the tracks and their vertical extent
#
# Use continuous longitudes around 180° only for the map. The dashed line marks the date line. The second panel shows layer centers in meters, with depth increasing downward.
# %%
@test all(i->lon[i]==-179.75+0.5*(cells[i][1]-1),eachindex(idx))
dates = Date(f["start"]) .+ Day.(0:dims[end]-1)
x = mod.(v.lon,360)
n = length(v.tracks)
# Horizontal keys omit both the depth and time strides.
h = mod1.(v.idx,prod(v.dims[1:end-2]))
fig = Figure(size=(1110,465))
ax=Axis(fig[1,1];xlabel="Longitude (°E)", ylabel="Latitude (°N)", title="(a) Event footprints", backgroundcolor=sea)
geographic!(ax,171:3:183,-74:3:-59)
vlines!(ax,[180];linestyle=:dash,linewidth=1.5,color=:black)
sel = unique(i->(h[i],v.predicted[i]),eachindex(h))
depthax=Axis(fig[1,2];xlabel="Date in 1995",ylabel="Layer center depth (m)",yreversed=true,
    xticks=dayticks(dates),title="(b) Vertical extent",backgroundcolor=sea)
gridlines!(depthax)
for k=1:n
    group=filter(i->v.predicted[i]==k,sel)
    scatter!(ax,x[group],v.lat[group];marker=[:circle,:rect,:utriangle,:diamond][k],markersize=11,color=case_colors[k],
        label="Event $k ($(length(v.tracks[k].day)) d)")
    frames=unique(i->(v.day[i],v.z[i]),findall(==(k),v.predicted))
    scatter!(depthax,v.day[frames],v.depth[v.z[frames]];color=case_colors[k],
        marker=[:circle,:rect,:utriangle,:diamond][k],markersize=12)
end
Legend(fig[2,1:2],ax;orientation=:horizontal,framevisible=true)
emit_figure(fig,"15_dateline_volumes")
# %% [markdown]
# ## 6. Count the largest event on each side
#
# Group the largest event by side of 180°. Show the first and last days and the busiest interior day with both sides occupied. The two colors now identify sides of the boundary. Each bar counts occupied cells across all layers.
# %%
dates = Date(f["start"]) .+ Day.(0:dims[end]-1)
k=argmax([sum(t.nvoxels) for t in v.tracks])
keep=findall(==(k),v.predicted)
t=v.tracks[k]
side = [c[1]<=360 ? 1 : 2 for c in v.cells]
sides=sort(unique(side[keep]))
@assert length(sides)==2
names = ["East of 180°","West of 180°"]
x = mod.(v.lon,360)
fig=Figure(size=(1100,625))
days=Int.(t.day)
counts=[count(i->v.day[i]==d && side[i]==s,keep) for d in days,s in sides]
@assert vec(sum(counts;dims=2))==t.nvoxels
both=findall(vec(all(counts.>0;dims=2)))
@assert !isempty(both)
mid=both[argmax(vec(sum(counts[both,:];dims=2)))]
moments=[1,clamp(mid,2,length(days)-1),length(days)]
palette=["#0072BD","#D95319"]
for (j,slot) in enumerate(moments)
    d=days[slot]
    ax=Axis(fig[1,j];title=panel(j,Dates.format(dates[d],"d u yyyy")),
        xlabel="Longitude (°E)", ylabel=j==1 ? "Latitude (°N)" : "", backgroundcolor=sea)
    geographic!(ax,177:3:183,-62:1:-59;col=j)
    vlines!(ax,[180];linestyle=:dash,color=ink)
    for (u,s) in enumerate(sides)
        points=unique(i->(x[i],v.lat[i]),filter(i->v.day[i]==d && side[i]==s,keep))
        scatter!(ax,x[points],v.lat[points];color=palette[u],markersize=12)
    end
    xlims!(ax,minimum(x[keep])-0.8,maximum(x[keep])+0.8)
    ylims!(ax,minimum(v.lat[keep])-0.45,maximum(v.lat[keep])+0.45)
end
ax=Axis(fig[2,1:3],title="(d) Daily voxel count",ylabel="Voxels",ygridvisible=true,xticks=dayticks(dates[days]))
for u=1:2
    barplot!(ax,1:length(days),counts[:,u];fillto=0,color=palette[u],label=names[u],strokecolor=:black,strokewidth=1.1,
        dodge=fill(u,length(days)),n_dodge=2)
end
Legend(fig[3,1:3],ax;orientation=:horizontal,framevisible=true)
emit_figure(fig,"15_dateline_history")
# %% [markdown]
# ## 7. Rotate the grid and compare every index
#
# Move the seam by half a turn. The bounded search now finds three groups immediately. Undo the rotation for every index and confirm that each event has exactly the original members.
# %%
n=first(v.dims)
rotate_index(i)=Int(i)-mod1(Int(i),n)+mod1(Int(i)+n÷2,n)
shifted=SparseMask(v.dims,rotate_index.(v.idx))
other,info=track_mhw_4d_lonlat(shifted)
@test info.n_components_before_periodic_union==3
@test sort([sort(rotate_index.(s)) for s in event_partition(other)])==event_partition(v.tracks)
println("Before union ",v.before," at the original seam, ",info.n_components_before_periodic_union," after rotation")
# %% [markdown]
# ## 8. Compare with the archive
#
# Only now use the archived membership labels. Match whole sets of indices so renumbering events leaves the check unchanged. Also check the stored reference tracks.
# %%
f=matread(joinpath(ROOT,"data","cases","dateline.mat"))
archive=vec(f["member"])
@test sort([v.idx[archive.==i] for i in unique(archive)])==event_partition(v.tracks)
@test strict_indexed_equal(v.tracks,indexed_from_mat(refcase("dateline")["tracks"],4))
# %% [markdown]
# ## What to look for
#
# The largest event contains 8,804 occupied positions. Moving the seam preserves the membership of all 9,937 positions. These checks cover the selected archive excerpts. They do not estimate detection performance for the full record.
