using MHWTracking
directory=isempty(ARGS) ? get(ENV,"MHW_DATA_DIR",normpath(joinpath(@__DIR__,".."))) : ARGS[1]
d=load_test_data(directory;binary_rule=:positive)
tracks=track_mhw_3d(d.mask,d.lon,d.lat,4)
println("Overlap events: ",length(tracks))
if !isempty(tracks)
    println("First event: days ",first(tracks[1].day),"–",last(tracks[1].day),
        "; occupied days=",length(tracks[1].day))
end
# Independent method, deliberately a different event definition.
# direct, info = track_mhw_3d_connected(d.mask)
