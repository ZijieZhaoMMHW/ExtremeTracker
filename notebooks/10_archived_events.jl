# %% [markdown]
# # 10 · Replaying two archived 4-D events
# These compact examples retain the original horizontal dimensions and every voxel of one archived event per grid. Only local time and depth origins shift. Replaying occupied cells tests connectivity and indexing, without claiming independent detection or full-archive validation.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
include(joinpath(ROOT,"examples","example_replay.jl"))
# %% [markdown]
# ## Verify all days, indices and counts against MATLAB
# Before seam union, each example contains multiple components. Compare the full lists after union and print their archive time and depth offsets.
# %%
for (name,event,d) in (("lonlat",regular_case,4),("llc",llc_case,5))
    f=matread(joinpath(ROOT,"test","fixtures","replay_$name.mat"))
    @test strict_indexed_equal([event.track],indexed_from_mat(f["tracks"],d))
    println(name," first day ",event.first_day," first depth index ",event.first_depth)
end
@test regular_case.info.n_components_before_periodic_union>1
@test llc_case.info.n_tile_components>1
# %% [markdown]
# ## Persistence by depth
# The color gives the number of active horizontal cells at a given depth and time. Grid cells differ in area, so the two panels use independent count scales.
# %%
fig=Figure(size=(1150,380))
for (k,(name,e)) in enumerate((("Regular grid, event 1154",regular_case),("LLC90, event 18",llc_case)))
    nz,nt=e.dims[end-1:end]; h=prod(e.dims[1:end-2])
    hist=zeros(Int,nt,nz)
    for i in e.cells
        hist[1+fld(i-1,h*nz),mod1(1+fld(i-1,h),nz)]+=1
    end
    @test vec(sum(hist;dims=2))==e.track.nvoxels
    days=e.first_day .+ (0:nt-1)
    layers=e.first_depth .+ (0:nz-1)
    ax=Axis(fig[1,2k-1],title=panel(k,name),xlabel="Archive day",ylabel="Depth index",
        xticks=days[1:cld(nt,6):end],yticks=layers,yreversed=true)
    hm=heatmap!(ax,days,layers,hist;colormap=:viridis)
    Colorbar(fig[1,2k],hm,label="Cells")
end
emit_figure(fig,"10_archived_depth_time")
