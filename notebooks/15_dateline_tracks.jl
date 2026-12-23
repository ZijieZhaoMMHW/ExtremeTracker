# %% [markdown]
# # 15 · Recover three events across the date line
# Three complete occupied tracks from the ECCOv4r4 half-degree 99th-percentile archive share a 19-day window in the Southern Ocean. We combine them into a single unlabeled input, retain all 720 longitude centers and trim latitude, depth and time. Run `example_volume('dateline')` in MATLAB.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
include(joinpath(ROOT,"notebooks","case_plots.jl"))
include(joinpath(ROOT,"examples","example_volume.jl"))
v=example_volume("dateline")
println(v.dims," from ",first(case_dates(v))," to ",last(case_dates(v)))
@test length(v.idx)==9937 && v.info.n_components_before_periodic_union==5
@test v.info.n_tracks==3
# %% [markdown]
# ## Keep the seam in the input, unwrap only for display
# In storage the first column sits at 179.75°W and the last at 179.75°E. For a continuous display, convert the former to 180.25°E. The dashed line marks 180°. At right, depth is measured at the actual level centers.
# %%
@test all(i->v.lon[i]==-179.75+0.5*(v.cells[i][1]-1),eachindex(v.idx))
emit_figure(volume_overview(v,"Southern Ocean  /  17 July – 4 August 1995"),"15_dateline_volumes")
# %% [markdown]
# ## Look above and below the surface
# Select the most populated event in this small example. Collapse repeated horizontal locations in the maps, then restore the depth dimension for the daily counts. The color changes at the storage boundary, even when both sides belong to the same event.
# %%
emit_figure(volume_history(v),"15_dateline_history")
# %% [markdown]
# ## Move the seam and repeat the experiment
# Rotate the longitude axis by half a world. The occupied cells now sit in the interior. Map the returned indices back and compare every voxel with the original result. This catches wrapping errors that preserve the final event count.
# %%
n=first(v.dims)
rotate_index(i)=Int(i)-mod1(Int(i),n)+mod1(Int(i)+n÷2,n)
shifted=SparseMask(v.dims,rotate_index.(v.idx))
other,info=track_mhw_4d_lonlat(shifted)
@test info.n_components_before_periodic_union==3
@test sort([sort(rotate_index.(s)) for s in event_partition(other)])==event_partition(v.tracks)
println("Before union ",v.before," at the original seam, ",info.n_components_before_periodic_union," after rotation")
# %% [markdown]
# ## Check the archive and the independent MATLAB run
# These checks test reconstruction of the selected events. The input omits unrelated events and holds no temperature values. No new detection or archive-wide inference is involved.
# %%
f=matread(joinpath(ROOT,"data","cases","dateline.mat"))
archive=vec(f["member"])
@test sort([v.idx[archive.==i] for i in unique(archive)])==event_partition(v.tracks)
@test strict_indexed_equal(v.tracks,indexed_from_mat(refcase("dateline")["tracks"],4))
