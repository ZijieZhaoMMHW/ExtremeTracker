using Test, MAT, MHWTracking
include(joinpath(@__DIR__,"..","test","reference_helpers.jl"))
data=load_test_data(get(ENV,"MHW_DATA_DIR",joinpath(@__DIR__,".."));binary_rule=:positive)
f=matread(joinpath(@__DIR__,"results","direct_real.mat"))
@testset "Real 3-D connected components" begin
    for (j,c) in enumerate((6,26))
        t,info=track_mhw_3d_connected(data.mask;connectivity=c)
        reference=indexed_from_mat(f["results"][j],3)
        @test event_partition(t)==event_partition(reference)
        @test length(t)==length(reference)
        @test all(a.day==b.day && a.nvoxels==b.nvoxels && a.indices==b.indices for (a,b) in zip(t,reference))
        println("Connectivity ",c," yielded ",length(t)," events from ",info.n_raw_components," components")
    end
end
