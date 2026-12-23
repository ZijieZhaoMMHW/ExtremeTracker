using MHWTracking, MAT

function example_volume(grid)
    grid in ("dateline", "llc") || error("Choose dateline or llc")
    f = matread(joinpath(@__DIR__, "..", "data", "cases", grid * ".mat"))
    dims, idx = Tuple(Int.(vec(f["dims"]))), Int.(vec(f["indices"]))
    @assert issorted(idx) && allunique(idx)
    mask = SparseMask(dims, idx)
    if grid == "dateline"
        tracks, info = track_mhw_4d_lonlat(mask)
        before = info.n_components_before_periodic_union
    else
        tracks, info = track_mhw_4d_llc(mask, load_seam_edges())
        before = info.n_tile_components
    end
    # Compare whole sets, allowing archive and computed labels to differ.
    member = vec(f["member"])
    expected = sort([idx[member .== k] for k in unique(member)])
    @assert event_partition(tracks) == expected
    @assert before > length(tracks)
    predicted = zeros(Int, length(idx))
    for (k, track) in enumerate(tracks), group in track.indices
        predicted[searchsortedfirst.(Ref(idx), Int.(group))] .= k
    end
    @assert all(>(0), predicted)
    cells = CartesianIndices(dims)[idx]
    z = getindex.(cells, length(dims)-1)
    day = getindex.(cells, length(dims))
    lon, lat, depth = vec(f["lon"]), vec(f["lat"]), vec(f["depth"])
    println("$grid, $(length(idx)) occupied voxels, $before components before joining, $(length(tracks)) after")
    (;grid, dims, idx, mask, tracks, info, before, predicted, cells, z, day, lon, lat, depth, start=f["start"])
end

if abspath(PROGRAM_FILE) == @__FILE__
    example_volume("dateline")
    example_volume("llc")
end
