using MHWTracking
mask=falses(8,6,3,7)
mask[1,3,1,1]=mask[8,4,2,2]=true
tracks,info=track_mhw_4d_lonlat(mask;min_duration=1)
@assert length(tracks)==1
println(info)
println(tracks[1].idx4)
