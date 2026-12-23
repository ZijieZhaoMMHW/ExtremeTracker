"""
    track_mhw_3d_connected(mask; connectivity=26, min_duration=5, time=[], ...)

Independent direct space-time method, with 6 or 26 connectivity and periodic
longitude. Each component can connect cells that have no same-location daily overlap.
Returns `(tracks, info)` exposing per-day global idx3.
"""
function track_mhw_3d_connected(mask::AbstractArray{<:Number,3};connectivity=26,
        min_duration::Real=5,time=Int[],mask_size=size(mask),save_file="",verbose=false)
    days,full=time_options(mask,time,mask_size,min_duration)
    cc=bwconncomp_periodic_lon(mask;connectivity)
    tracks,nraw=assemble_tracks(Val(3),cc.PixelIdxList,DSU(cc.NumObjects),days,prod(size(mask)[1:2]),min_duration)
    info=(method="direct_3d_periodic_lon_extension",mask_size=full,connectivity=connectivity,
        n_raw_components=nraw,n_tracks=length(tracks),min_duration=min_duration)
    verbose && println("Direct 3-D: $nraw components, $(length(tracks)) tracks")
    isempty(save_file) || save_tracks(save_file,tracks,info)
    tracks,info
end
