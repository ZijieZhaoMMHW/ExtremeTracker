"""
    track_mhw_4d_llc(mask, topology_or_seam_edges; time=[], mask_size=size(mask),
                     min_duration=5, save_file="", verbose=false)

Input `[i,j,tile,depth,time]`. Full 80 connectivity within each tile, then exact
seam edges with dz,dt ∈ -1:1. No ordinary adjacency along the tile axis. Reuse
an LLCTopology to avoid rebuilding and validating the horizontal topology.
Returns `(tracks, info)` with one-based global `idx5` per occupied global day.
"""
function track_mhw_4d_llc(mask::AbstractArray{<:Number,5},topology=load_seam_edges();
        time=Int[],mask_size=size(mask),min_duration::Real=5,save_file="",verbose=false)
    isempty(mask) && throw(ArgumentError("mask must be nonempty"))
    ni,nj,tiles,nz,nt=size(mask); n2=ni*nj*tiles; nspace=n2*nz
    topo=topology isa LLCTopology ? topology : LLCTopology(topology,(ni,nj,tiles))
    topo.grid_size==(ni,nj,tiles) || throw(DimensionMismatch("topology does not match mask"))
    days,full=time_options(mask,time,mask_size,min_duration)
    comps=Vector{Vector{Int}}(); boundary=Dict{Int,Int}(); byhorizontal=Dict{Int,Vector{Int}}()
    tilepixels=[Int[] for _ in 1:tiles]; ci5=CartesianIndices(size(mask))
    tile_dims=(ni,nj,nz,nt); tile_li=LinearIndices(tile_dims)
    for p in active_indices(mask)
        i,j,tile,z,t=Tuple(ci5[p]); push!(tilepixels[tile],tile_li[i,j,z,t])
    end
    for tile in 1:tiles
        cc=components(SparseMask(tile_dims,tilepixels[tile])); ci=CartesianIndices(cc.ImageSize)
        for pixels in cc.PixelIdxList
            id=length(comps)+1; globalpixels=Int[]
            for p in pixels
                i,j,z,t=Tuple(ci[p]); h=i+(j-1)*ni+(tile-1)*ni*nj
                gp=h+(z-1)*n2+(t-1)*nspace; push!(globalpixels,gp)
                if haskey(topo.neighbors,h)
                    boundary[gp]=id; push!(get!(byhorizontal,h,Int[]),gp)
                end
            end
            push!(comps,globalpixels)
        end
    end
    d=DSU(length(comps)); npairs=0
    for row in eachrow(topo.seam_edges)
        a,b=row; pairs=Set{Tuple{Int,Int}}()
        for p in get(byhorizontal,a,Int[])
            z=mod(fld(p-1,n2),nz)+1; t=fld(p-1,nspace)+1; source=boundary[p]
            for dt in -1:1,dz in -1:1
                zz=z+dz; tt=t+dt; 1<=zz<=nz && 1<=tt<=nt || continue
                target=get(boundary,b+(zz-1)*n2+(tt-1)*nspace,0)
                target>0 && target!=source && push!(pairs,(source,target))
            end
        end
        npairs+=apply_pairs!(d,pairs,length(comps))
    end
    tracks,nraw=assemble_tracks(Val(5),comps,d,days,nspace,min_duration)
    info=(method="tilewise_4d_bwconncomp_exact_llc_seam_union",mask_size=full,
        grid_size=(ni,nj,tiles,nz),ntime_local=nt,ntime_total=full[end],min_duration=min_duration,
        connectivity="full 3x3x3x3 within tile; exact seam union with dz,dt in -1:1",
        n_tile_components=length(comps),n_raw_components=nraw,n_tracks=length(tracks),
        n_seam_edges=size(topo.seam_edges,1),n_active_seam_cells=length(boundary),n_seam_component_pairs=npairs)
    verbose && println("LLC 4-D: $(length(comps)) tile components, $nraw unioned, $(length(tracks)) tracks")
    isempty(save_file) || save_tracks(save_file,tracks,info)
    tracks,info
end
