# %% [markdown]
# # 16 · Which native LLC tiles share a subsurface event?
#
# Recover four selected North Atlantic events from a combined ECCOv4r4 mask in March 1995. Preserve the 90 × 90 × 13 horizontal grid, eight layers and 25 days.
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
grid = "llc"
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
# Join tile-local components using the supplied LLC90 contacts. Five fragments become four events containing 3,057 occupied positions.
# %%
tracks,info = track_mhw_4d_llc(mask,load_seam_edges())
before = info.n_tile_components
@test (before,length(tracks),length(idx)) == (5,4,3057)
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
# Each symbol denotes one event in both panels. Plot the native cell centers directly. Depth increases downward. A map point can represent several dates and layers.
# %%
dates = Date(f["start"]) .+ Day.(0:dims[end]-1)
x = v.lon
n = length(v.tracks)
# Horizontal keys omit both the depth and time strides.
h = mod1.(v.idx,prod(v.dims[1:end-2]))
fig = Figure(size=(1110,465))
ax=Axis(fig[1,1];xlabel="Longitude (°E)", ylabel="Latitude (°N)", title="(a) Event footprints", backgroundcolor=sea)
geographic!(ax,-38:3:-26,26:3:41)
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
emit_figure(fig,"16_llc_volumes")
# %% [markdown]
# ## 6. Count the largest event on each side
#
# Group the largest event by tile. Show the first and last days and the busiest interior day with both sides occupied. The two colors now identify sides of the boundary. Each bar counts occupied cells across all layers.
# %%
dates = Date(f["start"]) .+ Day.(0:dims[end]-1)
k=argmax([sum(t.nvoxels) for t in v.tracks])
keep=findall(==(k),v.predicted)
t=v.tracks[k]
side = [c[3] for c in v.cells]
sides=sort(unique(side[keep]))
@assert length(sides)==2
names = ["Tile $i" for i in sides]
x = v.lon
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
    geographic!(ax,-38:4:-26,26:2:34;col=j)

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
emit_figure(fig,"16_llc_history")
# %% [markdown]
# ## 7. Withhold the seam table
#
# An empty contact table isolates the tiles. Set the minimum duration to one so short pieces survive. Find the one event shared by tiles 3 and 11.
# %%
isolated,raw=track_mhw_4d_llc(v.mask,zeros(Int,0,2);min_duration=1)
@test length(isolated)==v.before
tileids=getindex.(v.cells,3)
println("Tile sets after joining")
for k in eachindex(v.tracks)
    println("Event ",k,"   ",sort(unique(tileids[v.predicted.==k])))
end
@test sort(vcat(event_partition(isolated)...))==v.idx
@test length(v.tracks)==length(isolated)-1
println([count((predicted.==k).&(tileids.==h)) for h in (3,11)])
# %% [markdown]
# ## 8. Find an occupied seam pair
#
# Match the horizontal indices to the seam table and allow at most one step in layer and date. Check that both endpoints have the same event ID.
# %%
function first_contact(v,topo)
    n=prod(v.dims[1:3])
    for (i,p) in enumerate(v.idx)
        for q in get(topo.neighbors,mod1(p,n),Int[]), dz=-1:1, dt=-1:1
            z=v.z[i]+dz
            t=v.day[i]+dt
            1<=z<=v.dims[4] && 1<=t<=v.dims[5] || continue
            target=q+n*(z-1+v.dims[4]*(t-1))
            j=searchsortedfirst(v.idx,target)
            if j<=length(v.idx) && v.idx[j]==target
                return i,j
            end
        end
    end
    error("No occupied seam pair")
end
i,j=first_contact(v,load_seam_edges())
@test tileids[i]!=tileids[j] && v.predicted[i]==v.predicted[j]
for k in (i,j)
    println("Native (i, j, tile) ",Tuple(v.cells[k])[1:3],"   ",round(v.depth[v.z[k]];digits=1)," m   ",case_dates(v)[v.day[k]])
end
# %% [markdown]
# ## 9. Compare with the archive
#
# Only now use the archived membership labels. Match whole sets of indices so renumbering events leaves the check unchanged. Also check the stored reference tracks.
# %%
member=vec(matread(joinpath(ROOT,"data","cases","llc.mat"))["member"])
@test event_partition(v.tracks)==sort([v.idx[member.==k] for k in unique(member)])
@test strict_indexed_equal(v.tracks,indexed_from_mat(refcase("llc")["tracks"],5))
# %% [markdown]
# ## What to look for
#
# At 814.5 m, the track links cell (1, 17, 3) on 6 March 1995 to cell (73, 90, 11) on 7 March. Each triplet gives i, j and tile number. Only 30 of the 2,807 positions in the crossing event lie on tile 11. The other 2,777 lie on tile 3. These checks cover the selected archive excerpts. They do not estimate detection performance for the full record.
