"""
    bwconncomp_periodic_lon(mask; connectivity=ndims(mask)==2 ? 8 : 26)

For 2-D input, reproduce the local MATLAB helper: ordinary 8-connected
components followed by periodic longitude unions, retaining concatenation order.
For 3-D input, use explicit 6/26 space-time connectivity and longitude wrapping.
The 3-D behavior is an extension: the supplied helper is only 2-D.
"""
function bwconncomp_periodic_lon(mask::AbstractArray; connectivity=ndims(mask)==2 ? 8 : 26)
    ndims(mask) in (2,3) || throw(ArgumentError("expected a 2-D or 3-D mask"))
    if ndims(mask)==3
        return components(mask;periodic=true,connectivity)
    end
    connectivity==8 || throw(ArgumentError("MATLAB daily helper uses 8 connectivity"))
    cc=components(mask); nx,ny=size(mask)
    (nx<2 || cc.NumObjects<2) && return cc
    map=zeros(Int32,size(mask))
    for (c,ps) in enumerate(cc.PixelIdxList); map[ps].=c; end
    d=DSU(cc.NumObjects)
    for y in 1:ny
        a=Int(map[1,y]); a==0 && continue
        for yy in max(1,y-1):min(ny,y+1)
            b=Int(map[nx,yy]); b==0 && continue
            ra=root!(d,a); rb=root!(d,b); d.parent[rb]=ra
        end
    end
    out=Vector{Vector{Int}}(); ids=Dict{Int,Int}()
    for (c,ps) in enumerate(cc.PixelIdxList)
        r=root!(d,c)
        if !haskey(ids,r)
            push!(out,copy(ps)); ids[r]=length(out)
        else
            append!(out[ids[r]],ps)
        end
    end
    ConnectedComponents(8,size(mask),length(out),out)
end
