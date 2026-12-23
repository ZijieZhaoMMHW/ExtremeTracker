using MHWTracking, MAT, Test
function validate_boundaries()
    topo=load_seam_edges()
    f=matread(joinpath(@__DIR__,"..","test","fixtures","boundaries.mat"))
    edges=topo.seam_edges
    oracle=readlines(joinpath(@__DIR__,"..","data","llc_grid","spherical_vertex_pairs.csv"))[2:end]
    pairs=Set(minmax(parse.(Int,split(row,','))...) for row in oracle)
    @test Set(minmax(a,b) for (a,b) in eachrow(edges))==pairs
    @test size(edges)==(6910,2)
    @test size(load_seam_edges(key="sharedEdges").seam_edges,1)==2314
    @test size(load_seam_edges(key="cornerEdges").seam_edges,1)==4596
    nh=prod(topo.grid_size)
    dims=(topo.grid_size...,3,3)
    batch=Int.(vec(f["batches"]))
    @test length(batch)==size(edges,1) && minimum(batch)==1
    for (k,(dz,dt)) in enumerate(eachrow(Int.(f["offsets"])))
        for b in 1:maximum(batch)
            ids=findall(==(b),batch)
            a=edges[ids,1].+nh*(max(0,-dz)+3*max(0,-dt))
            c=edges[ids,2].+nh*(max(0,dz)+3*max(0,dt))
            tracks,info=track_mhw_4d_llc(SparseMask(dims,vcat(a,c)),topo;min_duration=1)
            expected=max(abs(dz),abs(dt))<=1 ? [sort!([x,y]) for (x,y) in zip(a,c)] : [[x] for x in vcat(a,c)]
            @test event_partition(tracks)==sort!(expected)
            @test length(tracks)==info.n_raw_components==f["llc_count"][k,b]
        end
    end
    a=45+90*44
    @test event_partition(first(track_mhw_4d_llc(SparseMask(dims,[a,a+8100]);min_duration=1)))==[[a],[a+8100]]
    for dt=-2:2,dz=-2:2,dy=-2:2
        dims=(8,5,5,5); ix=LinearIndices(dims)
        i=ix[1,3,3,3]; j=ix[8,3+dy,3+dz,3+dt]
        tracks,info=track_mhw_4d_lonlat(SparseMask(dims,[i,j]);min_duration=1)
        expected=max(abs(dy),abs(dz),abs(dt))<=1 ? [sort!([i,j])] : sort!([[i],[j]])
        @test event_partition(tracks)==expected
        @test info.n_raw_components==f["regular_count"][dy+3,dz+3,dt+3]
    end
    @test event_partition(first(track_mhw_4d_lonlat(SparseMask((8,5,5,5),[1,40]);min_duration=1)))==[[1],[40]]
    println("Compared ",length(batch)*size(f["offsets"],1)," LLC90 pairs, 125 longitude offsets and two controls.")
end
@testset "MATLAB and Julia boundary membership" validate_boundaries()
