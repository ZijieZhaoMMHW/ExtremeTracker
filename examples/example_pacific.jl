using MHWTracking, MAT

function example_pacific()
    f = matread(joinpath(@__DIR__, "..", "data", "cases", "pacific.mat"))
    x, lat = vec(f["lon"]), vec(f["lat"])
    # Inactive columns separate the edges of a regional crop on a periodic axis.
    lon = [first(x)-0.5; x; last(x)+0.5]
    mask = falses(length(lon), length(lat), size(f["mask"], 3))
    mask[2:end-1,:,:] .= f["mask"]
    overlap, audit = track_mhw_3d(mask, lon, lat, 1; return_audit=true)
    axial, _ = track_mhw_3d_connected(mask; connectivity=6)
    direct, info = track_mhw_3d_connected(mask; connectivity=26)
    allpaths, _ = track_mhw_3d_connected(mask; min_duration=1)
    @assert audit[:,1] == audit[:,2] == vec(sum(mask; dims=(1,2)))
    @assert all(iszero, audit[:,3:6])
    @assert (labels(allpaths, size(mask)) .> 0) == mask
    byday, bypath = labels(overlap, size(mask)), labels(direct, size(mask))
    # Only use the direct-track label after computing both partitions.
    parent = [only(unique(bypath[byday .== k])) for k in eachindex(overlap)]
    @assert all(>(0), parent)
    println("Daily overlap $(length(overlap)), direct $(length(direct)), axial $(length(axial)), unfiltered $(info.n_raw_components)")
    (;lon, lat, mask, start=f["start"], overlap, audit, axial, direct, info, byday, bypath, parent)
end

abspath(PROGRAM_FILE) == (@__FILE__) && example_pacific()
