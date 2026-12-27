# Export the largest connected event and its overlap labels for the two GIFs.
# Run via build_volume_animations.py using the repository's Julia environment.
using MHWTracking, MAT, Dates

function export_event(folder, name, expected)
    data = matread(joinpath(@__DIR__, "..", "data", "cases", name * ".mat"))
    dims = Tuple(Int.(vec(data["dims"])))
    idx = Int.(vec(data["indices"]))
    @assert issorted(idx) && allunique(idx)
    mask = SparseMask(dims, idx)
    if name == "dateline"
        direct, _ = track_mhw_4d_lonlat(mask)
        tracks, _ = track_mhw_4d_overlap(mask; periodic_lon=true, min_voxels=1)
    else
        edges = load_seam_edges()
        direct, _ = track_mhw_4d_llc(mask, edges)
        tracks, _ = track_mhw_4d_overlap_llc(mask, edges; min_voxels=1)
    end
    owner = zeros(Int, length(idx), 2)
    for (column, group) in enumerate((direct, tracks)), (k, t) in enumerate(group)
        ids = Int.(vcat(t.indices...))
        pos = searchsortedfirst.(Ref(idx), ids)
        @assert idx[pos] == ids && allunique(pos) && all(iszero, owner[pos, column])
        owner[pos, column] .= k
    end
    @assert all(>(0), owner)
    big = argmax([sum(t.nvoxels) for t in direct])
    inside = owner[:, 1] .== big
    order = sort(unique(owner[inside, 2]); by=k->sum(tracks[k].nvoxels), rev=true)
    ranks = [something(findfirst(==(k), order), 0) for k in owner[:, 2]]
    @assert (ranks .> 0) == inside
    @assert [count(==(r), ranks) for r in eachindex(order)] == expected
    cells = CartesianIndices(dims)
    open(joinpath(folder, name * ".csv"), "w") do io
        println(io, "date,lon,lat,depth,column,rank")
        for j in findall(inside)
            cell = Tuple(cells[idx[j]])
            date = Date(data["start"]) + Day(cell[end] - 1)
            lon = Float64(data["lon"][j])
            name == "dateline" && (lon = mod(lon, 360))
            depth = data["depth"][cell[end-1]]
            column = mod1(idx[j], prod(dims[1:end-2]))
            println(io, join((date, lon, data["lat"][j], depth, column, ranks[j]), ','))
        end
    end
end

export_event(only(ARGS), "dateline", [5766,3038])
export_event(only(ARGS), "llc", [1437,1050,320])
