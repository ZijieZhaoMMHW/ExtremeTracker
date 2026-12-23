function time_options(mask,time,mask_size,min_duration)
    dims=size(mask); full=Tuple(Int.(mask_size)); n=ndims(mask)
    length(full)==n && full[1:n-1]==dims[1:n-1] || throw(DimensionMismatch("mask_size spatial dimensions must match"))
    min_duration>=1 || throw(ArgumentError("min_duration must be >= 1"))
    days=isempty(time) ? collect(1:dims[end]) : vec(collect(time))
    length(days)==dims[end] || throw(DimensionMismatch("time length must match local time"))
    all(d->isinteger(d) && 1<=d<=full[end],days) || throw(ArgumentError("time labels must be integer indices within mask_size"))
    Int.(days),full
end
function assemble_tracks(::Val{N},comps,dsu,days,nspace,min_duration;alias=false) where N
    roots=[root!(dsu,c) for c in eachindex(comps)]
    rootids=sort!(unique(roots)); lookup=Dict(r=>i for (i,r) in enumerate(rootids))
    buckets=[Dict{Int,Vector{UInt64}}() for _ in rootids]
    for (c,pixels) in enumerate(comps)
        bucket=buckets[lookup[roots[c]]]
        for p in pixels
            localday=fld(p-1,nspace)+1; gd=days[localday]
            idx=UInt64(mod1(p,nspace))+UInt64(gd-1)*UInt64(nspace)
            push!(get!(bucket,gd,UInt64[]),idx)
        end
    end
    tracks=IndexedTrack{N}[]
    for bucket in buckets
        d=sort!(collect(keys(bucket))); length(d)>=min_duration || continue
        ix=[bucket[day] for day in d]
        push!(tracks,IndexedTrack{N}(Int32.(d),ix,UInt32.(length.(ix)),alias))
    end
    tracks,length(rootids)
end
function component_map(cc)
    map=zeros(Int32,cc.ImageSize)
    for (c,p) in enumerate(cc.PixelIdxList); map[p].=c; end
    map
end
function apply_pairs!(dsu,pairs,n)
    ps=sort!(collect(pairs);by=p->p[1]+n*(p[2]-1))
    for (a,b) in ps; union!(dsu,a,b); end
    length(ps)
end
