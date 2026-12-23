# %% [markdown]
# # 11 · Which LLC connections are added by vertex contact?
# A full 4-D neighborhood permits diagonal contact. The LLC table separates cell pairs sharing a physical edge from pairs sharing only one vertex.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
shared=load_seam_edges(key="sharedEdges")
corners=load_seam_edges(key="cornerEdges")
full=load_seam_edges()
a,b=corners.seam_edges[1,:]
dims=(90,90,13,2,2); nh=prod(dims[1:3])
mask=SparseMask(dims,[a,b+3nh])
@test length(first(track_mhw_4d_llc(mask,shared;min_duration=1)))==2
@test length(first(track_mhw_4d_llc(mask,full;min_duration=1)))==1
println("Corner indices ",(a,b)," • horizontal cells ",Tuple.(CartesianIndices(full.grid_size)[[a,b]]))
# %% [markdown]
# ## Compare tile-pair counts
# Each undirected pair appears once above and once below the diagonal. The color scale is common to both panels. Zero counts include tiles with no shared vertices.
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
    heatmap!(ax,1:13,1:13,counts;colormap=:viridis,colorrange=(0,180))
end
Colorbar(fig[1,3];limits=(0,180),colormap=:viridis,label="Pairs")
emit_figure(fig,"11_corner_contacts")
