using Test, Random, MAT, MHWTracking
include("reference_helpers.jl")
@testset "MHWTracking" begin
    include("test_tracking_3d.jl")
    include("test_tracking_4d.jl")
    include("test_overlap_4d.jl")
    include("test_overlap_llc.jl")
    include("../validation/validate_overlap_llc.jl")
    include("test_auxiliary.jl")
    include("test_seam_edges.jl")
    include("test_direct.jl")
    include("../validation/validate_seams.jl")
    include("test_io.jl")
    include("test_events.jl")
    include("test_cases.jl")
end
