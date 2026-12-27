@testset "Native LLC overlap contract" begin
    topo=LLCTopology([3 7;6 10],(3,2,2))
    mask=falses(3,2,2,2,3)
    mask[3,1,1,1,1:2].=true
    mask[1,1,2,2,2:3].=true
    args=(;min_voxels=1,min_duration=1)
    tr,info=track_mhw_4d_overlap_llc(mask,topo;args...)
    @test only(tr).nvoxels==[1,2,1]
    @test info.daily[:,1]==[1,2,1]
    @test only(tr).idx5==[[3],[27,43],[67]]
    @test (labels(tr,size(mask)).>0)==mask
    @test isempty(first(track_mhw_4d_overlap_llc(mask,topo)))
    @test only(first(track_mhw_4d_overlap_llc(mask,topo;min_voxels=2,min_duration=1))).day==[2]
    @test length(first(track_mhw_4d_overlap_llc(mask,zeros(Int,0,2);args...)))==2
    # Mapped days are absolute and gaps break continuity.
    mapped,_=track_mhw_4d_overlap_llc(mask,topo;args...,time=[5,6,8],mask_size=(3,2,2,2,9))
    @test [t.day for t in mapped]==[[5,6],[8]]
    @test event_partition(mapped)==[[99,123,139],[187]]
    @test_throws ArgumentError track_mhw_4d_overlap_llc(mask,topo;time=[1,1,3])
    @test_throws ArgumentError track_mhw_4d_overlap_llc(mask,topo;time=[3,2,1])
    @test_throws ArgumentError track_mhw_4d_overlap_llc(mask,topo;overlap_ratio=0)
    @test_throws ArgumentError track_mhw_4d_overlap_llc(mask,topo;min_voxels=0)
    @test_throws ArgumentError track_mhw_4d_overlap_llc(mask,topo;min_duration=1.25)
    @test_throws ArgumentError track_mhw_4d_overlap_llc(mask,topo;shared_edges=[2 10])
    @test_throws ArgumentError track_mhw_4d_overlap_llc(mask,topo;xc=ones(3,2,2))
    @test_throws DimensionMismatch track_mhw_4d_overlap_llc(mask)
    @test_throws ArgumentError track_mhw_4d_overlap_llc(fill(NaN,size(mask)),topo)
    @test isempty(first(track_mhw_4d_overlap_llc(falses(size(mask)),topo;args...)))
    # A mere change of tile index never denotes a spatial step.
    a=45+90*44
    dims=(90,90,13,1,1)
    pair=SparseMask(dims,[a,a+8100])
    @test event_partition(first(track_mhw_4d_overlap_llc(pair;args...)))==[[a],[a+8100]]
    # The two branches share exactly half of the smaller object.
    m=falses(3,2,2,1,2)
    m[2:3,1,1,1,1].=true
    m[3,1,1,1,2]=m[1,1,2,1,2]=true
    @test length(first(track_mhw_4d_overlap_llc(m,topo;args...)))==1
    @test length(first(track_mhw_4d_overlap_llc(m,topo;args...,overlap_ratio=0.51)))==2
end

@testset "Native merger and separation on rotated tiles" begin
    ref=matread(joinpath(@__DIR__,"fixtures","overlap_llc.mat"))
    mask=falses(90,90,13,1,7)
    mask[3:4,45,3,1,:].=true
    mask[46,87:88,11,1,:].=true
    mask[1:2,45,3,1,4].=true
    mask[46,89:90,11,1,4].=true
    tr,info=track_mhw_4d_overlap_llc(mask;min_voxels=1)
    @test length(tr)==2 && all(t->t.day==1:7,tr)
    @test info.daily[4,:]==[8,8,2,0,1]
    @test info.daily==ref["bridge_daily"]
    @test tr[1].idx5[4]==(20161:20164).+3*105300
    @test tr[2].idx5[4]==(88786:90:89056).+3*105300
    @test (labels(tr,size(mask)).>0)==mask
    test_indexed_exact(tr,indexed_from_mat(ref["bridge"],5))
    # Flip both row order and endpoint order of the entire seam table.
    reversed=reverse(load_seam_edges().seam_edges;dims=(1,2))
    q,_=track_mhw_4d_overlap_llc(mask,reversed;min_voxels=1)
    test_indexed_exact(q,tr)
end

@testset "Native field and exact MATLAB memberships" begin
    ref=matread(joinpath(@__DIR__,"fixtures","overlap_llc.mat"))
    f=matread(joinpath(@__DIR__,"..","data","cases","llc.mat"))
    dims=Tuple(Int.(vec(f["dims"])))
    ids=Int.(vec(f["indices"]))
    mask=SparseMask(dims,ids)
    topo=load_seam_edges()
    for (name,table,n,key,total,count) in (("all_sizes",topo,1,"daily",3057,7),
            ("no_seams",zeros(Int,0,2),1,"plain_daily",3057,8),
            ("filtered",topo,125,"filtered_daily",2131,1))
        tr,info=track_mhw_4d_overlap_llc(mask,table;min_voxels=n)
        test_indexed_exact(tr,indexed_from_mat(ref[name],5))
        @test info.daily==ref[key]
        @test length(tr)==count
        @test sum(sum(t.nvoxels) for t in tr)==total
        if n==1
            @test sort!(reduce(vcat,event_partition(tr)))==ids
        end
    end
end

@testset "Unsmoothed native archive replay and planar control" begin
    f=matread(joinpath(@__DIR__,"fixtures","event_llc.mat"))
    dims=Tuple(Int.(vec(f["dims"])))
    ids=Int.(vec(f["indices"]))
    mask=SparseMask(dims,ids)
    joined,ia=track_mhw_4d_overlap_llc(mask;min_voxels=1)
    isolated,ib=track_mhw_4d_overlap_llc(mask,zeros(Int,0,2);min_voxels=1)
    ref=matread(joinpath(@__DIR__,"fixtures","overlap_llc.mat"))["archive"]
    test_indexed_exact(joined,indexed_from_mat(ref["joined"],5))
    test_indexed_exact(isolated,indexed_from_mat(ref["isolated"],5))
    @test ia.daily==ref["daily"]
    @test ib.daily==ref["isolated_daily"]
    @test event_partition(joined)==[ids]
    @test length(only(joined).day)==12
    @test sort(length.(event_partition(isolated)))==[89,340]
    @test sort!(reduce(vcat,event_partition(isolated)))==ids

    # Single-tile regression with a temporary 3-D bridge and an empty day.
    a=falses(17,7,3,8)
    a[2:4,2:6,1:3,1:7].=true
    a[12:16,2:6,1:3,1:7].=true
    a[5:11,3:5,2,4].=true
    regular,stat=track_mhw_4d_overlap(a;min_voxels=1)
    single,stats=track_mhw_4d_overlap_llc(reshape(a,17,7,1,3,8),zeros(Int,0,2);min_voxels=1)
    @test event_partition(single)==event_partition(regular)
    @test stat.daily==stats.daily
    @test stat.daily[4,5]==1
end
