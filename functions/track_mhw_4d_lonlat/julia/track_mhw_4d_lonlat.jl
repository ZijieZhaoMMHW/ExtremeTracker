"""
    track_mhw_4d_lonlat(mask; time=[], mask_size=size(mask), min_duration=5,
                        add_idx5_alias=false, save_file="", verbose=false)

Full 80-connected `[lon,lat,depth,time]` components with periodic longitude,
bounded latitude/depth/time. Time labels affect global idx4 and occupied-day
filtering, not local adjacency. Returns `(tracks, info)`; exact MATLAB root
ordering and per-day concatenation are retained. NaN is nonzero and active.
"""
function track_mhw_4d_lonlat(mask::AbstractArray{<:Number,4};time=Int[],
        mask_size=size(mask),min_duration::Real=5,add_idx5_alias=false,save_file="",verbose=false)
    nx,ny,nz,nt=size(mask); nx>=2 || throw(ArgumentError("longitude needs at least two cells"))
    isempty(mask) && throw(ArgumentError("mask must be nonempty"))
    days,full=time_options(mask,time,mask_size,min_duration)
    cc=components(mask); map=component_map(cc); d=DSU(cc.NumObjects)
    pairs=Set{Tuple{Int,Int}}(); active_boundary=0
    for t in 1:nt,z in 1:nz,y in 1:ny,x in (1,nx)
        a=Int(map[x,y,z,t]); a==0 && continue; active_boundary+=1
        xx=x==1 ? nx : 1
        for dt in -1:1,dz in -1:1,dy in -1:1
            yy=y+dy; zz=z+dz; tt=t+dt
            (1<=yy<=ny && 1<=zz<=nz && 1<=tt<=nt) || continue
            b=Int(map[xx,yy,zz,tt]); b>0 && b!=a && push!(pairs,(a,b))
        end
    end
    npairs=apply_pairs!(d,pairs,cc.NumObjects)
    tracks,nraw=assemble_tracks(Val(4),cc.PixelIdxList,d,days,nx*ny*nz,min_duration;alias=Bool(add_idx5_alias))
    info=(method="regular_lonlat_4d_bwconncomp_periodic_lon_union",mask_size=full,
        grid_size=(nx,ny,nz),ntime_local=nt,ntime_total=full[end],min_duration=min_duration,
        connectivity="full 3x3x3x3 within regular lon-lat grid; periodic lon seam union with dlat,dz,dt in -1:1",
        index_field="idx4",has_idx5_alias=Bool(add_idx5_alias),
        n_components_before_periodic_union=cc.NumObjects,n_raw_components=nraw,n_tracks=length(tracks),
        n_lon_seam_edges=2sum(length(max(1,y-1):min(ny,y+1)) for y in 1:ny),
        n_active_lon_boundary_cells=active_boundary,n_lon_seam_component_pairs=npairs)
    verbose && println("Regular 4-D: $(cc.NumObjects) local components, $nraw unioned, $(length(tracks)) tracks")
    isempty(save_file) || save_tracks(save_file,tracks,info)
    tracks,info
end
