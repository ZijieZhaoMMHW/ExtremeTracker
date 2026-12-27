using MHWTracking, MAT

"""Replay the Southern Ocean field on its original periodic grid."""
function example_4d_overlap()
    f = matread(joinpath(@__DIR__,"..","data","cases","dateline.mat"))
    dims = Tuple(Int.(vec(f["dims"])))
    idx = Int.(vec(f["indices"]))
    mask = SparseMask(dims,idx)
    # The input contains only three selected tracks. No smoothing is applied.
    direct,_ = track_mhw_4d_lonlat(mask)
    all_sizes,info = track_mhw_4d_overlap(mask; periodic_lon=true,min_voxels=1)
    filtered,_ = track_mhw_4d_overlap(mask; periodic_lon=true)
    @assert sort!(reduce(vcat,event_partition(all_sizes))) == idx
    @assert info.daily[:,1] == info.daily[:,2]
    for (name,tracks) in (("Direct",direct),("Overlap, 1+",all_sizes),("Overlap, 125+",filtered))
        sizes = sort([Int(sum(tr.nvoxels)) for tr in tracks])
        println(name,"  ",length(tracks)," track(s), ",sum(sizes)," records, sizes ",sizes)
    end
    (;direct,all_sizes,filtered,info)
end

abspath(PROGRAM_FILE) == (@__FILE__) && example_4d_overlap()
