using MHWTracking, MAT

function example_atlantic()
    f = matread(joinpath(@__DIR__, "..", "data", "cases", "atlantic.mat"))
    lon, lat = vec(f["lon"]), vec(f["lat"])
    wet, raw = Bool.(f["wet"]), Float64.(f["raw"])
    raw[.!wet] .= NaN  # Exclude missing neighbors from the denominator.
    window = grid_nearby_index(lon, lat, 1.5)
    box = convzz(raw, window, wet)
    near, neighbors = knn_smooth(raw, lon, lat, wet, 49)
    @assert isequal(near, convzz(raw, neighbors, wet))
    ix, iy = 4:length(lon)-3, 4:length(lat)-3
    @assert isequal(box[ix,iy], f["window_reference"][ix,iy])
    changed = (box .>= 0.5) .!= (near .>= 0.5)
    println("Wet interior cells $(count(wet[ix,iy])), changed decisions $(count(changed[ix,iy]))")
    (;lon, lat, wet, raw, window, box, near, neighbors, changed, ix, iy)
end

abspath(PROGRAM_FILE) == (@__FILE__) && example_atlantic()
