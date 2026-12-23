using MAT, MHWTracking
function replay(grid)
    root=normpath(joinpath(@__DIR__,".."))
    f=matread(joinpath(root,"test","fixtures","event_$grid.mat"))
    dims=Tuple(Int.(vec(f["dims"])))
    cells=Int.(vec(f["indices"]))
    mask=SparseMask(dims,cells)
    tracks,info=grid=="llc" ? track_mhw_4d_llc(mask) : track_mhw_4d_lonlat(mask)
    @assert event_partition(tracks)==[cells]
    println(grid," archive track ",f["track_id"]," recovered ",length(cells)," voxels")
    (track=only(tracks),dims=dims,info=info,cells=cells,first_day=Int(f["first_day"]),first_depth=Int(f["first_depth"]))
end
regular_case=replay("lonlat")
llc_case=replay("llc")
