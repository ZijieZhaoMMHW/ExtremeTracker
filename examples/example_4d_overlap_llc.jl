using MAT, MHWTracking

"""Compare daily volume overlap on native LLC90 with and without seam contacts."""
function example_4d_overlap_llc()
    f = matread(joinpath(@__DIR__,"..","data","cases","llc.mat"))
    dims = Tuple(Int.(vec(f["dims"])))
    ids = Int.(vec(f["indices"]))
    mask = SparseMask(dims,ids)
    grid = load_seam_edges()
    joined, info = track_mhw_4d_overlap_llc(mask,grid; min_voxels=1)
    isolated, _ = track_mhw_4d_overlap_llc(mask,zeros(Int,0,2); min_voxels=1)
    screened, _ = track_mhw_4d_overlap_llc(mask,grid)
    for tracks in (joined,isolated)
        @assert sort!(reduce(vcat,event_partition(tracks))) == ids
    end
    # Derive tile membership from the native indices, without archived labels.
    tile(t) = sort!(unique([mod(fld(Int(p)-1,dims[1]*dims[2]),dims[3])+1
                           for day in t.idx5 for p in day]))
    crossing = only(filter(t->length(tile(t))>1,joined))
    @assert tile(crossing)==[3,11] && sum(crossing.nvoxels)==1050
    @assert length(joined)==7 && length(isolated)==8
    println("With seams: $(length(joined)) tracks. Without seams: $(length(isolated)) tracks.")
    println("Tiles 3 and 11: $(sum(crossing.nvoxels)) records on days $(first(crossing.day)) to $(last(crossing.day)).")
    println("Default size filter: $(length(screened)) track, $(sum(only(screened).nvoxels)) records.")
    (;joined,isolated,screened,crossing,info)
end

abspath(PROGRAM_FILE)==(@__FILE__) && example_4d_overlap_llc()
