using MHWTracking
file=isempty(ARGS) ? joinpath(@__DIR__,"..","data","llc_grid","seams.mat") : ARGS[1]
topology=load_seam_edges(file)
a,b=topology.seam_edges[1,:]; n2=prod(topology.grid_size)
mask=SparseMask((topology.grid_size...,2,3),[a,b+n2+n2*2])
tracks,info=track_mhw_4d_llc(mask,topology;min_duration=1)
@assert length(tracks)==1
println(info)
println(tracks[1].idx5)
