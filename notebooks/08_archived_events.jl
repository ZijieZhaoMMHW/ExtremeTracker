# %% [markdown]
# # 08 · Can the tracker reconstruct two archived events?
#
# Replay one regular-grid event and one native LLC90 event. Each input contains the occupied cells of a single known event. This checks grouping and indexing within those excerpts.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## 2. Read the occupied indices
#
# The original horizontal dimensions are preserved. Only the time and depth origins shift. Build a logical mask for each excerpt from its one-based, column-major indices.
# %%
regular = matread(joinpath(ROOT,"test","fixtures","event_lonlat.mat"))
llc = matread(joinpath(ROOT,"test","fixtures","event_llc.mat"))
function unpack(f)
    dims = Tuple(Int.(vec(f["dims"])))
    cells = Int.(vec(f["indices"]))
    mask = SparseMask(dims,cells)
    (;dims,cells,mask,first_day=Int(f["first_day"]),first_depth=Int(f["first_depth"]))
end
a,b = unpack(regular),unpack(llc)
println(a.dims," and ",b.dims)
# %% [markdown]
# ## 3. Join the fragments and check membership
#
# Each bounded search initially finds multiple fragments. Longitude wrapping recovers all 210 cells of event 1154 over six days. The LLC seams recover all 429 cells of event 18 over twelve days.
# %%
tr,info = track_mhw_4d_lonlat(a.mask)
regular_case = (;a...,track=only(tr),info)
@test event_partition(tr)==[a.cells]
tr,info = track_mhw_4d_llc(b.mask,load_seam_edges())
llc_case = (;b...,track=only(tr),info)
@test event_partition(tr)==[b.cells]
for (name,event,d) in (("lonlat",regular_case,4),("llc",llc_case,5))
    f=matread(joinpath(ROOT,"test","fixtures","replay_$name.mat"))
    @test strict_indexed_equal([event.track],indexed_from_mat(f["tracks"],d))
    println(name," first day ",event.first_day," first depth index ",event.first_depth)
end
@test regular_case.info.n_components_before_periodic_union>1
@test llc_case.info.n_tile_components>1
# %% [markdown]
# ## 4. Restore archive dates and layer numbers
#
# Sum each column to recover the daily voxel count. Color denotes occupied horizontal cells at a given layer and time. Grid cells differ in area and the two panels use independent scales.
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
emit_figure(fig,"08_archived_depth_time")
# %% [markdown]
# ## What to look for
#
# The regular record begins on archive day 33 at layer 40. Its daily totals are 36, 40, 40, 40, 40 and 14. The LLC record covers days 1–12 and layers 6–8. Other events were excluded from both masks.
