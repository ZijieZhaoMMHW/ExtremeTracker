# %% [markdown]
# # 04 · How do events cross LLC90 tile boundaries?
#
# Locate the 13 tiles on the actual ECCO grid, inspect the orientation of a seam and test four ways for cells to meet in depth and time. The geometry is real. The two-cell events are constructed controls.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## 2. Read the native coordinates and seam table
#
# Use one-based horizontal indices in i, j, tile order. Each row connects cells that share a physical vertex. Tile numbers alone do not imply adjacency.
# %%
include(joinpath(ROOT,"notebooks","case_plots.jl"));
gridfile=joinpath(ROOT,"test","fixtures","llc90_topology.mat")
grid=matread(gridfile)
topology=load_seam_edges()
horizontal=CartesianIndices(topology.grid_size)
XC,YC=Float64.(grid["XC"]),Float64.(grid["YC"])
edges=topology.seam_edges
@test size(edges)==(6910,2)
println("Grid: ",topology.grid_size," | seam pairs: ",size(edges,1))
# %% [markdown]
# ## 3. Locate the tiles and count their contacts
#
# Plot every twelfth cell center on the left. The right panel counts contacts symmetrically. Each physical pair appears twice in the matrix.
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
    colormap=Makie.Categorical(case_colors[1:13]),colorrange=(0.5,13.5),markersize=3.5)
Colorbar(fig[2,1],sc;vertical=false,label="Tile ID",ticks=(1:13,string.(1:13)))
xlims!(ax,-180,180); ylims!(ax,-90,90)
ax2=Axis(fig[1,2],title="(b) Seam pairs",xlabel="Tile B",ylabel="Tile A",aspect=DataAspect(),xticks=1:2:13,yticks=1:2:13)
hm=heatmap!(ax2,1:13,1:13,seam_counts;colormap=:viridis)
Colorbar(fig[1,3],hm,label="Pair count")
emit_figure(fig,"04_llc_geography_and_topology")
# %% [markdown]
# ## 4. Inspect the orientation of one seam
#
# Choose the tile pair with the most contacts. Match each endpoint by row in the table, preserving the original order. Tiles 4 and 1 form the selected pair. Red diamonds mark the first contact. A rotated edge needs no manual reversal.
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
# ## 5. Track four depth and time offsets
#
# Place two cells on the first selected pair. Blue points share one event. Orange indicates a second event. Two-step gaps in either depth or time break the link.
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
# ## 6. Test all 6,910 seam pairs
#
# The supplied batches separate unrelated contacts. Check the nine combinations of one-step offsets and four two-step controls. Verify the component sizes and members for all 89,830 pair cases. This check runs without rewriting the reference data.
# %%
f = matread(joinpath(ROOT,"test","fixtures","boundaries.mat"))
batches = Int.(vec(f["batches"]))
offsets = Int.(f["offsets"])
dims = (topology.grid_size...,3,3)
@testset "All LLC90 contacts" begin
    for (k,(dz,dt)) in enumerate(eachrow(offsets))
        join_pair = max(abs(dz),abs(dt)) <= 1
        for group in 1:maximum(batches)
            ids = findall(==(group),batches)
            left = edges[ids,1] .+ n2*(max(0,-dz)+3*max(0,-dt))
            right = edges[ids,2] .+ n2*(max(0,dz)+3*max(0,dt))
            mask = SparseMask(dims,vcat(left,right))
            tracks,info = track_mhw_4d_llc(mask,topology;min_duration=1)
            expected = join_pair ? [sort([i,j]) for (i,j) in zip(left,right)] :
                                   [[i] for i in vcat(left,right)]
            @test event_partition(tracks)==sort(expected)
            @test length(tracks)==info.n_raw_components==f["llc_count"][k,group]
        end
    end
end
println(size(edges,1)*size(offsets,1)," pair cases")
# %% [markdown]
# ## 7. Check the small reference grids
#
# For five additional masks, load the matching two-tile topology. Compare the complete daily indices and counts for every track.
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
# %% [markdown]
# ## What to look for
#
# The four panels give 1, 1, 2 and 2 events. A location on another tile is reachable only through a supplied contact. Example 09 isolates corner contacts and example 14 follows an observed crossing.
