# %% [markdown]
# # 16 · Which LLC tiles belong to the same subsurface event?
# The March 1995 North Atlantic excerpt contains four complete tracks from the ECCOv4r4 99th-percentile archive. Occupied levels are centered below 550 m. Preserve i, j and all 13 tiles. Use only the supplied spherical vertex pairs to connect adjacent tiles. In MATLAB run `example_volume('llc')`.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
include(joinpath(ROOT,"notebooks","case_plots.jl"))
include(joinpath(ROOT,"examples","example_volume.jl"))
v=example_volume("llc")
println(v.dims," from ",first(case_dates(v))," to ",last(case_dates(v)))
println("Layer centers in m ",round.(v.depth;digits=1))
@test length(v.idx)==3057 && v.info.n_tile_components==5
@test v.info.n_tracks==4
# %% [markdown]
# ## Use the actual LLC center coordinates
# A point represents a native grid center. We skip regridding, interpolation and area weighting. Two events can occupy a similar horizontal location while occupying different layers.
# %%
emit_figure(volume_overview(v,"North Atlantic  /  2–26 March 1995"),"16_llc_volumes")
# %% [markdown]
# ## Separate tile identity from event identity
# The map sequence colors native tiles within a single recovered track. Each pair of bars counts occupied cells through the water column on the two tiles for one date.
# %%
emit_figure(volume_history(v),"16_llc_history")
# %% [markdown]
# ## Withhold the seam table
# An empty table leaves all tile components separate. Set the duration filter to one day to retain every fragment. Restore the table and verify that only the intended components join. Neighboring tile numbers have no special meaning.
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
# %% [markdown]
# ## Locate an actual contact
# Enumerate touching voxels on different tiles. The depth and day offsets must each be at most one. Printing one pair makes the seam logic inspectable down to both original i, j positions.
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
# ## Confirm memberships before interpreting the plot
# The input contains selected tracks only. The four groups provide a check on false joins among these excerpts. They provide no estimate of detection performance elsewhere.
# %%
member=vec(matread(joinpath(ROOT,"data","cases","llc.mat"))["member"])
@test event_partition(v.tracks)==sort([v.idx[member.==k] for k in unique(member)])
@test strict_indexed_equal(v.tracks,indexed_from_mat(refcase("llc")["tracks"],5))
