@testset "Archived 4-D cross-boundary events" begin
    for (grid,d) in (("lonlat",4),("llc",5))
        f=matread(joinpath(@__DIR__,"fixtures","event_$grid.mat"))
        dims=Tuple(Int.(vec(f["dims"])))
        ids=Int.(vec(f["indices"]))
        input=SparseMask(dims,ids)
        result,info=d==4 ? track_mhw_4d_lonlat(input) : track_mhw_4d_llc(input)
        expected=matread(joinpath(@__DIR__,"fixtures","replay_$grid.mat"))
        @test event_partition(result)==[ids]
        @test info.n_tracks==1
        @test d==4 ? info.n_components_before_periodic_union>1 : info.n_tile_components>1
        test_indexed_exact(result,indexed_from_mat(expected["tracks"],d))
    end
end
@testset "Dateline, custom SPN grid, buffer and endpoints" begin
    f=matread(joinpath(@__DIR__,"fixtures","spn_options.mat"))
    lon,lat=vec(f["lon"]),vec(f["lat"])
    tr=overlap_from_mat(f["tr"])
    r,daily,n,x,y=spn(tr,lon,lat,f["data"],1,1.2,27,"none",225)
    @test isapprox(only(r),f["radius"];atol=1e-10)
    @test float_match(only(daily),only(f["daily"]))
    @test float_match(n,reshape(f["normalized"],size(n)))
    @test float_match(x,f["x"]) && float_match(y,f["y"])
    @test isequal(n[:,:,1,1,1],daily[1][:,:,1])
    @test isequal(n[:,:,5,1,1],daily[1][:,:,end])
    single_day=Track3D([91],[[1.]],[[3.]],91,1,Int[],Int[])
    r,s,t,_,_=spn([single_day],lon,lat,f["data"][:,:,1],0;res=6)
    @test only(r)==0 && all(==(f["data"][1,3,1]),t)
    @test size(spn(Track3D[],lon,lat,f["data"],1)[3])==(100,100,5,0,1)
    @test_throws ArgumentError spn(tr,lon,lat,f["data"],0;buffer_km=-1)
    @test_throws ArgumentError spn(tr,lon,lat,f["data"],0;res=3)
    @test_throws ArgumentError spn(tr,lon,lat,f["data"],0;extrap_method=:bad)
end
