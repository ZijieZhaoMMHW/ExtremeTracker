using MHWTracking, MAT

function example_australia()
    f = matread(joinpath(@__DIR__, "..", "data", "cases", "australia_2013.mat"))
    lon, lat = vec(f["lon_used"]), vec(f["lat_used"])
    area, anomaly, s = f["area_used"], f["data_anom"], f["tracks"]
    # This public excerpt supplies day and coordinates only. Zero denotes
    # unavailable origin metadata. No split history is inferred.
    coords(c) = [Float64.(vec(p)) for p in vec(c)]
    track = Track3D(Int.(vec(s["day"])), coords(s["xloc"]), coords(s["yloc"]),
                    0, 0, Int[], Int[])
    mask = falses(size(anomaly))
    score = zeros(length(track.day))
    for j in eachindex(track.day)
        pixels = CartesianIndex.(Int.(track.xloc[j]), Int.(track.yloc[j]))
        view(mask,:,:,j)[pixels] .= true
        score[j] = sum(view(anomaly,:,:,j)[pixels] .* area[pixels])
    end
    replay, _ = track_mhw_3d_connected(mask)
    @assert event_partition(replay) == [findall(vec(mask))]
    peak = argmax(score)
    radii, snapshots, norm, x, y = spn([track], lon, lat, anomaly, 1;
        radius_factor=2, res=50, extrap_method=:none, buffer_km=223)
    r, daily, stages = only(radii), only(snapshots), norm[:,:,:,1,1]
    @assert isequal(stages, daily[:,:,1:3:end])
    println("Peak day $peak of $(length(score)), R = $(round(r; digits=3)) km")
    (;lon, lat, anomaly, area, track, mask, score, replay, peak, r, daily, stages, x, y)
end

abspath(PROGRAM_FILE) == (@__FILE__) && example_australia()
