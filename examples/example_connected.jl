using MHWTracking
# A moving cell crosses the longitude seam with no same-cell overlap.
mask=falses(12,7,6)
for day=1:6
    mask[mod1(day+10,12),3+isodd(day),day]=true
end
t26,_=track_mhw_3d_connected(mask)
t6,_=track_mhw_3d_connected(mask;connectivity=6,min_duration=1)
overlap=track_mhw_3d(mask,0:30:330,-3:3,1)
@assert length(t26)==1 && length(t6)==6 && isempty(overlap)
println("26-neighbor event days ",only(t26).day," and indices ",only(t26).idx3)
