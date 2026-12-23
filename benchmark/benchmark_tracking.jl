using MHWTracking, Random, Statistics

function measure(name,f,shape)
    f() # compile this workload before measurement
    times=Float64[]; bytes=Int[]
    for _ in 1:3
        GC.gc()
        m=@timed f()
        push!(times,m.time); push!(bytes,m.bytes)
    end
    result=f()
    count_tracks=result isa Tuple ? length(result[1]) : length(result)
    println(name," shape=",shape," median_seconds=",median(times)," median_allocated_bytes=",median(bytes)," tracks=",count_tracks)
end

rng=MersenneTwister(20261008)
regular=rand(rng,60,30,5,12).<0.02
measure("regular_4d",()->track_mhw_4d_lonlat(regular;min_duration=1),size(regular))
topology=load_seam_edges(joinpath(@__DIR__,"..","data","llc_grid","seams.mat"))
dims=(topology.grid_size...,3,12)
llc=SparseMask(dims,rand(rng,1:prod(dims),5000))
measure("LLC90_4d_sparse",()->track_mhw_4d_llc(llc,topology;min_duration=1),size(llc))

if !isempty(ARGS)
    d=load_test_data(ARGS[1];binary_rule=:positive)
    measure("real_3d_overlap",()->track_mhw_3d(d.mask,d.lon,d.lat,4),size(d.mask))
    measure("real_3d_direct26",()->track_mhw_3d_connected(d.mask),size(d.mask))
end
