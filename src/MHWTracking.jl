module MHWTracking

using Statistics
using MAT
import DelaunayTriangulation as DT
import MiniQhull

export Track3D, IndexedTrack, ConnectedComponents, LLCTopology, SparseMask,
    track_mhw_3d, track_mhw_3d_connected, track_mhw_4d_lonlat, track_mhw_4d_llc,
    track_mhw_4d_overlap, track_mhw_4d_overlap_llc,
    bwconncomp_periodic_lon, grid_nearby_index, convzz, knn_smooth, spn, load_seam_edges,
    load_test_data, load_matlab_tracks, event_partition, partition_equal, labels

include("types.jl")
include("connectivity.jl")
include(joinpath(@__DIR__, "..", "functions", "bwconncomp_periodic_lon", "julia", "bwconncomp_periodic_lon.jl"))
include("grid_topology.jl")
include(joinpath(@__DIR__, "..", "functions", "load_seam_edges", "julia", "load_seam_edges.jl"))
include("smoothing.jl")
include(joinpath(@__DIR__, "..", "functions", "grid_nearby_index", "julia", "grid_nearby_index.jl"))
include(joinpath(@__DIR__, "..", "functions", "convzz", "julia", "convzz.jl"))
include(joinpath(@__DIR__, "..", "functions", "knn_smooth", "julia", "knn_smooth.jl"))
include(joinpath(@__DIR__, "..", "functions", "track_mhw_3d", "julia", "track_mhw_3d.jl"))
include("tracking_4d.jl")
include(joinpath(@__DIR__, "..", "functions", "track_mhw_4d_overlap", "julia", "track_mhw_4d_overlap.jl"))
include(joinpath(@__DIR__, "..", "functions", "track_mhw_4d_overlap_llc", "julia", "track_mhw_4d_overlap_llc.jl"))
include(joinpath(@__DIR__, "..", "functions", "track_mhw_4d_lonlat", "julia", "track_mhw_4d_lonlat.jl"))
include(joinpath(@__DIR__, "..", "functions", "track_mhw_4d_llc", "julia", "track_mhw_4d_llc.jl"))
include(joinpath(@__DIR__, "..", "functions", "track_mhw_3d_connected", "julia", "track_mhw_3d_connected.jl"))
include(joinpath(@__DIR__, "..", "functions", "spn", "julia", "spn.jl"))
include("io.jl")

end
