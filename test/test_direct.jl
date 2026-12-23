@testset "Direct space-time tracking and spherical KNN" begin
    f=matread(joinpath(@__DIR__,"fixtures","direct.mat"))
    for (i,a) in enumerate(f["masks"]), (j,c) in enumerate((6,26))
        tracks,_=track_mhw_3d_connected(a;connectivity=c,min_duration=1)
        expected=indexed_from_mat(f["outputs"][i,j],3)
        test_indexed_exact(tracks,expected)
        @test event_partition(tracks)==event_partition(expected)
    end
    for (i,a) in enumerate(f["masks"])
        cc=bwconncomp_periodic_lon(a[:,:,1])
        @test cc.NumObjects==f["daily"][i]["NumObjects"]
        @test cc.PixelIdxList==[Int.(vecmat(p)) for p in vecmat(f["daily"][i]["PixelIdxList"])]
    end
    t,_=track_mhw_3d_connected(f["masks"][5];min_duration=1,time=vec(f["days"]),mask_size=(9,6,9))
    test_indexed_exact(t,indexed_from_mat(f["remap"],3))
    args=(f["data"],vec(f["lon"]),vec(f["lat"]),f["ocean"])
    s,nn=knn_smooth(args...,4)
    @test all(nn[i]==vecmat(f["neighbors"][i]) for i in eachindex(nn))
    @test isequal(s,f["smoothed"])
    @test isequal(convzz(f["data"],nn,f["ocean"]),s)
    @test_throws ArgumentError knn_smooth(args...,0)
    @test all(isnan,first(knn_smooth(args[1:3]...,falses(size(args[1])),2)))
end
