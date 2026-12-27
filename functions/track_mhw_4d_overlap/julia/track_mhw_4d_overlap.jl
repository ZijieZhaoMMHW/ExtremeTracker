# Daily 3-D overlap following Sun et al. (2023), doi:10.1038/s41561-023-01325-w.
# Input starts at the event mask. No correlation or smoothing step is applied.

# Fragment repair uses 18 neighbours, excluding corner-only contacts.
function overlap_fragments(cells, dims, periodic)
    remaining = Set(cells)
    parts = Vector{Int}[]
    ci, li = CartesianIndices(dims), LinearIndices(dims)
    for seed in sort(cells)
        seed in remaining || continue
        queue = [seed]
        delete!(remaining, seed)
        for p in queue
            x, y, z = Tuple(ci[p])
            for k in -1:1, j in -1:1, i in -1:1
                1 <= abs(i)+abs(j)+abs(k) <= 2 || continue
                q = (periodic ? mod1(x+i,dims[1]) : x+i, y+j, z+k)
                within_bounds(q,dims) || continue
                r = li[q...]
                if r in remaining
                    delete!(remaining,r)
                    push!(queue,r)
                end
            end
        end
        push!(parts,queue)
    end
    parts
end

function repair_overlap!(buckets, dims, grid)
    for i in eachindex(buckets)
        parts = overlap_fragments(buckets[i],dims,grid)
        length(parts) < 2 && continue
        main = argmax(length.(parts))
        for (k,fragment) in enumerate(parts)
            k == main && continue
            for j in eachindex(buckets)
                i == j && continue
                joined = vcat(buckets[j],fragment)
                if length(overlap_fragments(joined,dims,grid)) <=
                   length(overlap_fragments(buckets[j],dims,grid))
                    buckets[j] = joined
                    setdiff!(buckets[i],fragment)
                    break
                end
            end
        end
    end
end

# Unwrap along the shortest occupied arc for an optional periodic x axis.
function overlap_center(cells, ci, nx, periodic)
    xyz = ci[cells]
    x = getindex.(xyz,1)
    if periodic
        u = sort(unique(x))
        gaps = diff(vcat(u,first(u)+nx))
        start = u[mod1(argmax(gaps)+1,length(u))]
        x[x .< start] .+= nx
    end
    (mean(x), mean(p->p[2],xyz), mean(p->p[3],xyz))
end

function overlap_distance(p, c, nx, periodic)
    dx = abs(p[1]-c[1])
    periodic && (dx = abs(mod(dx+nx/2,nx)-nx/2))
    dx^2 + (p[2]-c[2])^2 + (p[3]-c[3])^2
end

function apportion_overlap(patch, ids, old, dims, periodic)
    ci = CartesianIndices(dims)
    centers = [overlap_center(old[i],ci,dims[1],periodic) for i in ids]
    previous = Dict(p=>j for (j,i) in enumerate(ids) for p in old[i])
    buckets = [Int[] for _ in ids]
    for p in patch
        j = get(previous,p,0)
        if j == 0
            j = argmin(k->overlap_distance(ci[p],centers[k],dims[1],periodic),eachindex(ids))
        end
        push!(buckets[j],p)
    end
    repair_overlap!(buckets,dims,periodic)
    buckets
end

function overlap_slice(mask, t, dims)
    day = selectdim(mask,ndims(mask),t)
    all(x->x==0 || x==1,day) || throw(ArgumentError("supply a binary mask without missing values"))
    day
end
function overlap_slice(mask::SparseMask, t, dims)
    n = prod(dims)
    slice = searchsortedfirst(mask.indices,(t-1)*n+1):searchsortedlast(mask.indices,t*n)
    SparseMask(dims,mask.indices[slice] .- (t-1)*n)
end

"""
    track_mhw_4d_overlap(mask; min_voxels=125, overlap_ratio=0.5,
                         min_duration=5, periodic_lon=false)

Track daily 26-connected volumes in a binary longitude × latitude × depth × day
mask. Link by the intersection divided by the smaller count, retaining split
branches under their parent. Resolve competing claims by previous membership,
then index-space distance and 18-neighbour fragment repair. No smoothing.
Return (tracks, info) with one-based global idx4 and daily pre-duration counts.
"""
function track_mhw_4d_overlap(mask::AbstractArray{<:Real,4}; min_voxels::Real=125,
        overlap_ratio::Real=0.5, min_duration::Real=5, periodic_lon::Bool=false)
    result,stats = volume_overlap(mask,periodic_lon,min_voxels,overlap_ratio,min_duration,axes(mask,4))
    result,(;min_voxels,overlap_ratio,min_duration,periodic_lon,
            stats.n_raw_components,stats.n_tracks,stats.daily)
end

daily_volumes(day, periodic::Bool) = components(day; periodic, connectivity=26).PixelIdxList

# Grid-specific spatial labelling, distance and fragment repair feed a common
# temporal matcher. Positions are local to the day until final index assembly.
function volume_overlap(mask::AbstractArray{T,N},grid,min_voxels,overlap_ratio,min_duration,days) where {T,N}
    all(>(0),size(mask)) || throw(ArgumentError("all mask dimensions must be positive"))
    for k in (min_voxels,min_duration)
        k >= 1 && isinteger(k) || throw(ArgumentError("positive integer thresholds required"))
    end
    0 < overlap_ratio <= 1 || throw(ArgumentError("overlap_ratio must be in (0,1]"))
    dims = size(mask)[1:end-1]
    ndays, n = size(mask,N), prod(dims)
    tracks = IndexedTrack{N}[]
    active_ids = Int[]
    old = Vector{Int}[]
    daily = zeros(Int,ndays,5)
    for t in 1:ndays
        if t>1 && days[t]!=days[t-1]+1
            empty!(old)
            empty!(active_ids)
        end
        day = overlap_slice(mask,t,dims)
        allparts = daily_volumes(day,grid)
        parts = filter(p->length(p)>=min_voxels,allparts)
        object = Dict(p=>j for (j,part) in enumerate(parts) for p in part)
        claims = [Int[] for _ in parts]
        splits = 0
        for (i,cells) in enumerate(old)
            hits = Dict{Int,Int}()
            for p in cells
                j = get(object,p,0)
                j == 0 || (hits[j] = get(hits,j,0)+1)
            end
            links = 0
            for (j,v) in hits
                if v/min(length(cells),length(parts[j])) >= overlap_ratio
                    push!(claims[j],i)
                    links += 1
                end
            end
            splits += links > 1
        end

        current = [Int[] for _ in active_ids]
        for (part,ids) in zip(parts,claims)
            if isempty(ids)
                push!(tracks,IndexedTrack{N}(Int32[],Vector{UInt64}[],UInt32[],false))
                push!(active_ids,length(tracks))
                push!(current,part)
            elseif length(ids)==1
                append!(current[only(ids)],part)
            else
                buckets = apportion_overlap(part,ids,old,dims,grid)
                for (i,cells) in zip(ids,buckets)
                    append!(current[i],cells)
                end
            end
        end

        # Every retained cell must have exactly one owner before duration filtering.
        keep = findall(!isempty,current)
        for i in keep
            tr = tracks[active_ids[i]]
            cells = sort!(current[i])
            for p in cells
                pop!(object,p,0)>0 || error("duplicate or invalid voxel on day $t")
            end
            push!(tr.day,days[t])
            push!(tr.indices,UInt64.(cells .+ (days[t]-1)*n))
            push!(tr.nvoxels,length(cells))
        end
        isempty(object) || error("unassigned voxels on day $t")
        active_ids,old = active_ids[keep],current[keep]
        daily[t,:] .= (sum(length,allparts;init=0),sum(length,old;init=0),
                       length(old),splits,count(ids->length(ids)>1,claims))
    end
    result = filter(tr->length(tr.day)>=min_duration,tracks)
    info = (;min_voxels,overlap_ratio,min_duration,n_raw_components=length(tracks),
            n_tracks=length(result),daily)
    result,info
end
