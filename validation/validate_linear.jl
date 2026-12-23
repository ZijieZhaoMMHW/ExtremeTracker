using MHWTracking, MAT, Test
include(joinpath(@__DIR__,"..","test","reference_helpers.jl"))
include(joinpath(@__DIR__,"..","examples","tasman_data.jl"))
data=load_tasman_data(get(ENV,"MHW_TASMAN_DATA_DIR",joinpath(@__DIR__,"..","data","tasman_sea")))
@testset "MATLAB linear extrapolation round trip" begin
    for flag=0:1
        f=matread(joinpath(@__DIR__,"results","matlab_upstream_linear_spn_$flag.mat"))
        r,s,n,x,y=spn(data.tracks,data.lon,data.lat,data.anomaly,flag;extrap_method=:linear)
        @test isequal(r,vecmat(f["radius"]))
        @test isequal(only(s),only(f["snapshots"]))
        @test isequal(n,reshape(f["normalized"],size(n)))
        @test isequal(x,f["xunit"])
        @test isequal(y,f["yunit"])
        println("Finished MATLAB backend round trip for flag ",flag); flush(stdout)
    end
end
