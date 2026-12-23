# %% [markdown]
# # 04 · ECCO LLC90: actual grid and seam mappings
# Use the packaged user-provided LLC90 grid and 6,910 shared-vertex seam pairs. The tile axis itself adds no adjacency; cross-tile connections use only the supplied pairs. No connections are inferred from tile numbers.
# Synthetic two-cell MHW inputs test the actual topology; they do not establish agreement on a real large four-dimensional MHW array.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
gridfile=joinpath(ROOT,"test","fixtures","llc90_topology.mat")
grid=matread(gridfile)
topology=load_seam_edges()
horizontal=CartesianIndices(topology.grid_size)
XC,YC=Float64.(grid["XC"]),Float64.(grid["YC"])
edges=topology.seam_edges
@test size(edges)==(6910,2)
println("Grid: ",topology.grid_size," | seam pairs: ",size(edges,1))
# %% [markdown]
# ## Geographic grid distribution and seam counts between tiles
# The left panel subsamples actual XC/YC centers, colored by tile ID, without rearranging tiles into a regular longitude/latitude grid. The right panel displays seam-pair counts symmetrically.
# %%
seam_counts=zeros(Int,13,13)
for (a,b) in eachrow(edges)
    ta,tb=horizontal[a][3],horizontal[b][3]
    seam_counts[ta,tb]+=1; seam_counts[tb,ta]+=1
end
fig=Figure(size=(1150,500))
ax=Axis(fig[1,1],title="(a) LLC90 grid")
geographic!(ax,-120:60:120,-60:30:60)
colsize!(fig.layout,1,Relative(0.60))
ids=collect(1:12:length(XC)); tile=[horizontal[i][3] for i in ids]
sc=scatter!(ax,vec(XC)[ids],vec(YC)[ids];color=tile,
    colormap=Makie.Categorical(Makie.categorical_colors(:tab20,13)),colorrange=(0.5,13.5),markersize=3.5)
Colorbar(fig[2,1],sc;vertical=false,label="Tile ID",ticks=(1:13,string.(1:13)))
xlims!(ax,-180,180); ylims!(ax,-90,90)
ax2=Axis(fig[1,2],title="(b) Seam pairs",xlabel="Tile B",ylabel="Tile A",aspect=DataAspect(),xticks=1:2:13,yticks=1:2:13)
hm=heatmap!(ax2,1:13,1:13,seam_counts;colormap=:viridis)
Colorbar(fig[1,3],hm,label="Pair count")
emit_figure(fig,"04_llc_geography_and_topology")
# %% [markdown]
# ## Inspect the actual orientation of one tile pair
# Select the tile pair with the most seams and plot endpoint i/j coordinates in the supplied pair order. Red diamonds mark the first pair. Points with matching sequence numbers define the connection; do not flip an edge based on its apparent direction.
# %%
pair_index=argmax(seam_counts)
ta,tb=Tuple(pair_index)
pair_rows=findall(r->Set([horizontal[edges[r,1]][3],horizontal[edges[r,2]][3]])==Set([ta,tb]),axes(edges,1))
side_a=Int[]; side_b=Int[]
for row in pair_rows
    a,b=edges[row,:]
    if horizontal[a][3]==ta
        push!(side_a,a); push!(side_b,b)
    else
        push!(side_a,b); push!(side_b,a)
    end
end
fig=Figure(size=(970,510))
for (c,(tile,ids)) in enumerate([(ta,side_a),(tb,side_b)])
    ax=Axis(fig[1,c],title=panel(c,"Tile $tile"),xlabel="i index",ylabel="j index",aspect=DataAspect())
    outside!(ax,1,c,1)
    scatter!(ax,[horizontal[i][1] for i in ids],[horizontal[i][2] for i in ids];
        color=collect(1:length(ids)),colormap=:viridis,colorrange=(1,length(ids)),markersize=7)
    xlims!(ax,-2,93); ylims!(ax,-2,93)
    p=horizontal[ids[1]]
    scatter!(ax,[p[1]],[p[2]];marker=:diamond,color=:crimson,markersize=19)
end
Colorbar(fig[1,3];colormap=:viridis,limits=(1,length(side_a)),label="Pair order")
emit_figure(fig,"04_llc_orientation")
# %% [markdown]
# ## Cross-seam depth/time diagonals and two-step gaps
# Inputs retain all five dimensions `[i,j,tile,depth,time]`. A one-step depth/time diagonal connects; a gap of two in either direction does not. Blue and orange distinguish different events. A and B identify the two endpoints. Complete voxel membership is compared.
# %%
a,b=edges[first(pair_rows),:]; n2=prod(topology.grid_size)
cases=[("Same day, layer",1,1,1,1,1),
       ("Diagonal",1,2,1,2,1),
       ("Depth gap",1,3,1,1,2),
       ("Time gap",1,1,1,3,2)]
fig=Figure(size=(1120,330))
for (c,(name,za,zb,da,db,expected)) in enumerate(cases)
    dims=(topology.grid_size...,3,3)
    ia=a+(za-1)*n2+(da-1)*n2*3; ib=b+(zb-1)*n2+(db-1)*n2*3
    result,info=track_mhw_4d_llc(SparseMask(dims,[ia,ib]),topology;min_duration=1)
    @test length(result)==expected
    memberships=expected==1 ? [sort(UInt64[ia,ib])] : sort([[UInt64(ia)],[UInt64(ib)]])
    @test event_partition(result)==memberships
    ax=Axis(fig[1,c],title=panel(c,name),xlabel="Local day",ylabel="Depth index",xticks=1:3,yticks=1:3)
    outside!(ax,1,c,1)
    scatter!(ax,[da,db],[za,zb];color=expected==1 ? [:royalblue,:royalblue] : [:royalblue,:darkorange],markersize=20)
    if da==db && za==zb
        text!(ax,da,za;text="A + B",offset=(0,12),align=(:center,:bottom),fontsize=19)
    else
        text!(ax,[da,db],[za,zb];text=["A","B"],offset=(0,12),align=(:center,:bottom),fontsize=19)
    end
    xlims!(ax,0.5,3.5); ylims!(ax,0.5,3.75)
end
emit_figure(fig,"04_llc_seam_cases")
# %% [markdown]
# ## Exhaustive seam validation
# Reuse the delivered validation script to check all 6,910 pairs over nine immediate depth/time offsets and four gap controls, totaling 89,830 pair cases.
# Sixteen spatial batches isolate the pairs. Check raw component counts and all voxel memberships against the MATLAB tests and analytic expectations.
# %%
include(joinpath(ROOT,"validation","validate_seams.jl"))
# %% [markdown]
# ## Synthetic four-dimensional MATLAB references
# Also compare event/day/idx5/nvoxels with actual outputs from the original MATLAB implementation as a numeric reference for cross-tile connectivity.
# %%
f=matread(joinpath(ROOT,"test","fixtures","llc4d.mat"))
small_topology=LLCTopology(f["seamEdges"],(3,2,2))
@testset "LLC MATLAB synthetic fixtures" begin
    for i in eachindex(f["masks"])
        actual,_=track_mhw_4d_llc(f["masks"][i],small_topology;min_duration=1)
        expected=indexed_from_mat(f["tracks"][i],5)
        @test strict_indexed_equal(actual,expected)
        @test partition_equal(actual,expected)
    end
end
