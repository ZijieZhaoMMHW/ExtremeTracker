# %% [markdown]
# # 09 · Which LLC90 cells touch only at a corner?
#
# Two cells on different tiles can share a vertex without sharing an edge. Change only the seam table to see when this affects the event count.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## 2. Load the three seam tables
#
# Each undirected row contains two horizontal indices. The 2,314 shared edges and 4,596 vertex-only pairs form the full set of 6,910 contacts.
# %%
shared=load_seam_edges(key="sharedEdges")
corners=load_seam_edges(key="cornerEdges")
full=load_seam_edges()
println([size(t.seam_edges,1) for t in (shared,corners,full)])
# %% [markdown]
# ## 3. Track one diagonal step
#
# Place the first corner pair on layers 1 and 2 of consecutive days. A minimum duration of one keeps both isolated cells visible. Compare the tracks with and without the vertex contacts.
# %%
a,b=corners.seam_edges[1,:]
dims=(90,90,13,2,2); nh=prod(dims[1:3])
mask=SparseMask(dims,[a,b+3nh])
@test length(first(track_mhw_4d_llc(mask,shared;min_duration=1)))==2
@test length(first(track_mhw_4d_llc(mask,full;min_duration=1)))==1
println("Corner indices ",(a,b)," • horizontal cells ",Tuple.(CartesianIndices(full.grid_size)[[a,b]]))
# %% [markdown]
# ## 4. Count contacts for each tile pair
#
# Plot the two types of contact on the same scale. Each pair appears on both sides of the diagonal. Sum the upper triangle to count each pair once.
# %%
fig=Figure(size=(1000,520))
for (j,(title,topo)) in enumerate((("Shared edge",shared),("Vertex only",corners)))
    counts=zeros(Int,13,13)
    for (i,k) in eachrow(topo.seam_edges)
        u,v=cld(i,8100),cld(k,8100)
        counts[u,v]+=1; counts[v,u]+=1
    end
    ax=Axis(fig[1,j],title=panel(j,title),xlabel="Tile",ylabel="Tile",aspect=DataAspect(),xticks=1:13,yticks=1:13)
    outside!(ax,1,j,1)
    heatmap!(ax,1:13,1:13,counts;colormap=:viridis,colorrange=(0,320))
end
Colorbar(fig[1,3];limits=(0,320),colormap=:viridis,label="Pairs")
emit_figure(fig,"09_corner_contacts")
# %% [markdown]
# ## What to look for
#
# The first corner contact connects [1, 1, 1] to [90, 25, 10] in i, j, tile order. This single contact turns two events into one.
