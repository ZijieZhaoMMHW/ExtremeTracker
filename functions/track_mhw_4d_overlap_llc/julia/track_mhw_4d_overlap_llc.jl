# Native LLC adaptation of the daily Sun et al. (2023) overlap tracker.
# The tile number is a routing key only. It never enters a distance.
const LLC90_DATA = joinpath(@__DIR__,"..","..","..","data","llc_grid")
struct OverlapLLC
    topology::LLCTopology
    shared::Set{Tuple{Int,Int}}
    coordinates::Union{Nothing,Tuple{Array{Float64,3},Array{Float64,3}}}
end

function overlap_llc_grid(topology,dims,shared_edges,xc,yc)
    topo = topology isa LLCTopology ? topology : LLCTopology(topology,dims)
    topo.grid_size == dims || throw(DimensionMismatch("topology does not match mask"))
    pairs = Set(minmax(a,b) for (a,b) in eachrow(topo.seam_edges))
    native = dims == (90,90,13)
    shared = if isnothing(shared_edges)
        if native
            full = load_seam_edges(key="sharedEdges")
            intersect(pairs,Set(minmax(a,b) for (a,b) in eachrow(full.seam_edges)))
        else
            copy(pairs)
        end
    else
        table = LLCTopology(shared_edges,dims)
        Set(minmax(a,b) for (a,b) in eachrow(table.seam_edges))
    end
    issubset(shared,pairs) || throw(ArgumentError("shared_edges must be a subset of the seam table"))
    if isnothing(xc) && isnothing(yc)
        if !native
            return OverlapLLC(topo,shared,nothing)
        end
        data = matread(joinpath(LLC90_DATA,"centers.mat"))
        xc, yc = data["XC"],data["YC"]
    end
    for v in (xc,yc)
        v isa AbstractArray{<:Real,3} && size(v)==dims && all(isfinite,v) ||
            throw(ArgumentError("supply finite XC and YC arrays matching the horizontal grid"))
    end
    all(y->abs(y)<=90,yc) || throw(ArgumentError("YC must be in degrees latitude"))
    OverlapLLC(topo,shared,(Float64.(xc),Float64.(yc)))
end

# Flood only occupied voxels. Within a tile the spatial stencil is 26 or 18.
# At a vertex-only contact a depth step would be a three-axis diagonal.
function llc_volume_groups(cells,dims,grid,repair)
    ni,nj,ntiles,nz = dims
    nh = ni*nj*ntiles
    ci = CartesianIndices(dims)
    remaining = Set(cells)
    groups = Vector{Int}[]
    for seed in cells
        seed in remaining || continue
        delete!(remaining,seed)
        q = [seed]
        for p in q
            i,j,_,z = Tuple(ci[p])
            for dz in max(1-z,-1):min(nz-z,1), dj in max(1-j,-1):min(nj-j,1),
                    di in max(1-i,-1):min(ni-i,1)
                repair && di!=0 && dj!=0 && dz!=0 && continue
                r = p+di+ni*dj+nh*dz
                if r in remaining
                    delete!(remaining,r)
                    push!(q,r)
                end
            end
            h = mod1(p,nh)
            neighbors = get(grid.topology.neighbors,h,nothing)
            isnothing(neighbors) && continue
            for k in neighbors
                span = repair && !(minmax(h,k) in grid.shared) ? 0 : 1
                for zz in max(1,z-span):min(nz,z+span)
                    r = k+(zz-1)*nh
                    if r in remaining
                        delete!(remaining,r)
                        push!(q,r)
                    end
                end
            end
        end
        push!(groups,sort!(q))
    end
    groups
end

daily_volumes(day, grid::OverlapLLC) =
    llc_volume_groups(active_indices(day),size(day),grid,false)
overlap_fragments(cells,dims,grid::OverlapLLC) =
    llc_volume_groups(sort(cells),dims,grid,true)

# Use a unit sphere to avoid both the longitude cut and the rotation of tiles.
function llc_xyz(h,coords)
    lon,lat = coords
    x,y = deg2rad(lon[h]),deg2rad(lat[h])
    (cos(y)*cos(x),cos(y)*sin(x),sin(y))
end
chord2(a,b) = sum(abs2,a.-b)
function llc_spacing(patch,dims,coords)
    ni,nj = dims[1:2]
    nh = prod(dims[1:3])
    steps = Float64[]
    for h in unique(mod1.(patch,nh))
        a = llc_xyz(h,coords)
        ni>1 && push!(steps,sqrt(chord2(a,llc_xyz(h+(mod(h,ni)==0 ? -1 : 1),coords))))
        nj>1 && push!(steps,sqrt(chord2(a,llc_xyz(h+(mod1(h,ni*nj)>ni*(nj-1) ? -ni : ni),coords))))
    end
    isempty(steps) && return 1.0
    step = median(steps)
    step>0 || throw(ArgumentError("grid centers give zero local spacing"))
    step
end
function llc_center(cells,nh,coords)
    v = (0.0,0.0,0.0)
    for p in cells
        v = v .+ llc_xyz(mod1(p,nh),coords)
    end
    r = sqrt(sum(abs2,v))
    r > 1e-12*length(cells) || throw(ArgumentError("undefined spherical centroid"))
    v ./ r, mean(p->fld(p-1,nh)+1,cells)
end

function apportion_overlap(patch,ids,old,dims,grid::OverlapLLC)
    ni,nj,ntiles,nz = dims
    nh = ni*nj*ntiles
    tile(p) = mod(fld(p-1,ni*nj),ntiles)+1
    t = tile(first(patch))
    # A single-tile merger must reduce exactly to the regular index-space rule.
    if all(p->tile(p)==t,patch) && all(i->all(p->tile(p)==t,old[i]),ids)
        localdims = (ni,nj,nz)
        localidx(p) = mod1(p,ni*nj)+fld(p-1,nh)*ni*nj
        globalidx(p) = mod1(p,ni*nj)+(t-1)*ni*nj+fld(p-1,ni*nj)*nh
        prior = [localidx.(old[i]) for i in ids]
        buckets = apportion_overlap(localidx.(patch),eachindex(ids),prior,localdims,false)
        return [globalidx.(b) for b in buckets]
    end
    owner = Dict(p=>j for (j,i) in enumerate(ids) for p in old[i])
    buckets = [Int[] for _ in ids]
    free = Int[]
    for p in patch
        j = get(owner,p,0)
        j==0 ? push!(free,p) : push!(buckets[j],p)
    end
    if !isempty(free)
        coords = grid.coordinates
        isnothing(coords) && throw(ArgumentError("supply xc and yc for a cross-tile merger with new cells"))
        scale = llc_spacing(patch,dims,coords)
        centers = [llc_center(old[i],nh,coords) for i in ids]
        for p in free
            v,z = llc_xyz(mod1(p,nh),coords),fld(p-1,nh)+1
            best,winner = Inf,1
            for (k,(center,depth)) in enumerate(centers)
                d = chord2(v,center)/scale^2+(z-depth)^2
                if k==1 || d < best - 1e-10*max(1.0,best)
                    best,winner = d,k
                end
            end
            push!(buckets[winner],p)
        end
    end
    repair_overlap!(buckets,dims,grid)
    buckets
end

"""
    track_mhw_4d_overlap_llc(mask, topology=load_seam_edges();
        min_voxels=125, overlap_ratio=0.5, min_duration=5, time=[], mask_size=size(mask),
        shared_edges=nothing, xc=nothing, yc=nothing)

Daily 3-D overlap on native binary [i,j,tile,depth,day] masks, including SparseMask.
Join spatial seam contacts before size filtering. Temporal links require shared
voxels on consecutive days. The supplied LLC90 tables include shared-edge and
vertex-only contacts and native cell centers. On custom grids supply the shared
subset for 18-neighbour repair and longitude/latitude centers for cross-tile merges.
Returns tracks with day, idx5, nvoxels and daily diagnostics in info.
"""
function track_mhw_4d_overlap_llc(mask::AbstractArray{<:Real,5},topology=load_seam_edges();
        min_voxels::Real=125,overlap_ratio::Real=0.5,min_duration::Real=5,
        time=Int[],mask_size=size(mask),shared_edges=nothing,xc=nothing,yc=nothing)
    grid = overlap_llc_grid(topology,size(mask)[1:3],shared_edges,xc,yc)
    days,full = time_options(mask,time,mask_size,min_duration)
    issorted(days) && allunique(days) || throw(ArgumentError("days must be strictly increasing"))
    tracks,stats = volume_overlap(mask,grid,min_voxels,overlap_ratio,min_duration,days)
    tracks,merge(stats,(;mask_size=full,grid_size=size(mask)[1:4],index_field="idx5",
        n_seam_edges=size(grid.topology.seam_edges,1),n_shared_edges=length(grid.shared)))
end
