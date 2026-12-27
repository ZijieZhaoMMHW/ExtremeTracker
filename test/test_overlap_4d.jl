@testset "Daily volume overlap without smoothing" begin
    a=falses(24,12,7,7)
    a[3:7,4:8,2:6,:].=true
    a[13:20,4:8,2:6,:].=true
    a[8:12,4:8,2:6,4].=true
    tr,info=track_mhw_4d_overlap(a)
    @test length(tr)==2
    @test all(t->t.day==1:7,tr)
    @test tr[1].nvoxels==[125,125,125,200,125,125,125]
    @test tr[2].nvoxels==[200,200,200,250,200,200,200]
    @test info.daily[4,:]==[450,450,2,0,1]
    @test (labels(tr,size(a)).>0)==a
    @test isempty(first(track_mhw_4d_overlap(a;min_duration=8)))
    @test isempty(first(track_mhw_4d_overlap(falses(4,3,2,2))))
    @test_throws ArgumentError track_mhw_4d_overlap(fill(NaN,2,1,1,1))
    @test_throws ArgumentError track_mhw_4d_overlap(a;min_voxels=0)
    @test_throws ArgumentError track_mhw_4d_overlap(a;overlap_ratio=1.1)
    @test_throws ArgumentError track_mhw_4d_overlap(a;min_duration=1.5)

    # Exact equality passes the overlap threshold. Empty days terminate tracks.
    b=falses(7,2,1,5)
    b[1:2,1,1,1].=true
    b[2:3,1,1,2].=true
    b[2:3,1,1,4:5].=true
    for (ratio,expected) in ((0.5,2),(0.51,3))
        q,_=track_mhw_4d_overlap(b;min_voxels=1,min_duration=1,overlap_ratio=ratio)
        @test length(q)==expected
        @test (labels(q,size(b)).>0)==b
    end
    # Corner contact across depth. A purely temporal diagonal does not link.
    c=falses(8,4,3,2)
    c[1,2,1,1]=c[8,3,2,1]=c[2,2,1,2]=true
    for periodic in (true,false)
        q,_=track_mhw_4d_overlap(c;min_voxels=1,min_duration=1,periodic_lon=periodic)
        @test length(q)==(periodic ? 2 : 3)
    end
    @test length(MHWTracking.overlap_fragments([1,14],(3,3,3),false))==2
    @test length(MHWTracking.overlap_fragments([1,13],(3,3,3),false))==1
    s=falses(9,4,2,2)
    s[2:8,2,1,1].=true
    s[[2,8],2,1,2].=true
    branches,audit=track_mhw_4d_overlap(s;min_voxels=1,min_duration=1)
    @test only(branches).nvoxels==[7,2]
    @test audit.daily[2,4]==1
end

@testset "Southern Ocean overlap and seam rotation" begin
    f=matread(joinpath(@__DIR__,"..","data","cases","dateline.mat"))
    dims=Tuple(Int.(vec(f["dims"])))
    idx=Int.(vec(f["indices"]))
    a=SparseMask(dims,idx)
    # The longitude rotation puts two inactive columns on each side.
    xx=Int.(round.((mod.(vec(f["lon"]),360).-169.25)./0.5)).+1
    cropped=falses(32,dims[2:end]...)
    pts=[CartesianIndex(x,c[2],c[3],c[4]) for (x,c) in zip(xx,CartesianIndices(dims)[idx])]
    cropped[pts].=true
    @test count(cropped)==length(idx)==9937
    ref=matread(joinpath(@__DIR__,"fixtures","sun_overlap_4d.mat"))
    for (cut,sizes) in ((1,[30,1103,3038,5766]),(125,[522,8764]))
        r,info=track_mhw_4d_overlap(a;min_voxels=cut,min_duration=1,periodic_lon=true)
        q,_=track_mhw_4d_overlap(cropped;min_voxels=cut,min_duration=1)
        @test sort([sum(t.nvoxels) for t in q])==sizes
        L=labels(q,size(cropped))[pts]
        expected=sort([idx[L.==k] for k in 1:length(q)])
        @test event_partition(r)==expected
        group=vec(ref["case$cut"])
        @test expected==sort([idx[group.==k] for k in 1:maximum(group)])
        @test sum(info.daily[:,2])==sum(sizes)
        @test sort([sum(t.nvoxels) for t in first(track_mhw_4d_overlap(a;periodic_lon=true,min_voxels=cut))])==
              (cut==1 ? sizes : [8764])
    end
end
