using Test, MHWTracking, MAT

# ID at each supplied global index. Also enforce day labels and voxel counts.
function llc_overlap_owners(tr,info,indices,stride)
    who=Dict{Int,Int}()
    @assert sum(info.daily[:,1])==length(indices) && info.daily[:,1]==info.daily[:,2]
    for (i,track) in enumerate(tr)
        @assert length(track.day)==length(track.idx5)==length(track.nvoxels)
        @assert all(==(1),diff(track.day))
        for (d,ids,n) in zip(track.day,track.idx5,track.nvoxels)
            @assert n==length(ids) && issorted(ids)
            for idx in ids
                p=Int(idx)
                @assert fld(p-1,stride)+1==d && !haskey(who,p)
                who[p]=i
            end
        end
    end
    @assert length(who)==length(indices)
    map(p->who[p],indices)
end

function validate_overlap_llc()
    root=normpath(joinpath(@__DIR__,".."))
    topo=load_seam_edges()
    edges=topo.seam_edges
    binary=matread(joinpath(root,"test","fixtures","boundaries.mat"))
    ref=matread(joinpath(root,"test","fixtures","overlap_llc.mat"))
    batches=Int.(vec(binary["batches"]))
    offsets=Int.(binary["offsets"])
    oracle=readlines(joinpath(root,"data","llc_grid","spherical_vertex_pairs.csv"))[2:end]
    @test Set(minmax(a,b) for (a,b) in eachrow(edges))==
          Set(minmax(parse.(Int,split(line,','))...) for line in oracle)
    @test size(edges)==(6910,2) && length(batches)==6910 && size(offsets)==(13,2)
    shared=load_seam_edges(key="sharedEdges").seam_edges
    coords=matread(joinpath(root,"data","llc_grid","centers.mat"))
    original=matread(joinpath(root,"test","fixtures","llc90_topology.mat"))
    @test coords["XC"]==original["XC"]
    @test coords["YC"]==original["YC"]
    grid=MHWTracking.overlap_llc_grid(topo,topo.grid_size,shared,coords["XC"],coords["YC"])
    @test length(grid.shared)==2314
    nh=prod(topo.grid_size)
    dims=(topo.grid_size...,3,3)
    stride=nh*3
    # One geometry load. Every case uses the same public tracking algorithm.
    options=(;min_voxels=1,shared_edges=shared,xc=grid.coordinates[1],yc=grid.coordinates[2])
    for (k,(dz,dt)) in enumerate(eachrow(offsets)), b in 1:maximum(batches)
        rows=findall(==(b),batches)
        a=edges[rows,1].+nh*(max(0,-dz)+3*max(0,-dt))
        c=edges[rows,2].+nh*(max(0,dz)+3*max(0,dt))
        join=dt==0 && abs(dz)<=1
        mask=SparseMask(dims,vcat(a,c))
        tr,info=track_mhw_4d_overlap_llc(mask,topo;options...,min_duration=1)
        expected=join ? [sort([u,v]) for (u,v) in zip(a,c)] : [[u] for u in vcat(a,c)]
        @test event_partition(tr)==sort!(expected)
        @test llc_overlap_owners(tr,info,hcat(a,c),stride)==ref["pair_ids"][rows,:,k]
        join || continue
        # 18-neighbour repair forbids a diagonal in all three spatial axes.
        parts=MHWTracking.overlap_fragments(vcat(a,c),dims[1:4],grid)
        expect=Vector{Int}[]
        for (u,v) in zip(a,c)
            if dz==0 || minmax(mod1(u,nh),mod1(v,nh)) in grid.shared
                push!(expect,sort([u,v]))
            else
                push!(expect,[u],[v])
            end
        end
        @test sort(parts)==sort!(expect)
        inputs=hcat(a,a.+stride,c.+stride,c.+2stride)
        tr,info=track_mhw_4d_overlap_llc(SparseMask(dims,vec(inputs)),topo;options...,min_duration=3)
        @test event_partition(tr)==sort!([sort(row) for row in eachrow(inputs)])
        @test llc_overlap_owners(tr,info,inputs,stride)==ref["pass_ids"][rows,:,dz+2]
    end
    println("LLC daily overlap: 89,830 two-voxel cases, 20,730 three-day crossings and 20,730 repair checks.")
end
@testset "Native overlap, seam geometry and exact MATLAB labels" validate_overlap_llc()
