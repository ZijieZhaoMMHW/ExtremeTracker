# track_mhw_4d_lonlat

Track connected volumes on a regular longitude × latitude × depth × time grid.

[Julia source](julia/track_mhw_4d_lonlat.jl) · [MATLAB source](matlab/track_mhw_4d_lonlat.m) · [Julia example](../../examples/example_4d_lonlat.jl) · [MATLAB example](../../examples/example_4d_lonlat.m) · [MATLAB walkthrough](../../examples/matlab/03_lonlat.md) · [Julia notebook](../../notebooks/03_regular_4d.ipynb) · [Tests](../../test/test_tracking_4d.jl)

## Julia

```julia
tracks, info = track_mhw_4d_lonlat(mask; min_duration=5)
```

## MATLAB

```matlab
[tracks,info] = track_mhw_4d_lonlat(mask,'MinDuration',5);
```

## Interpretation

Every interior voxel has up to 80 neighbors. Across the longitude seam, latitude, depth and time may each differ by at most one index. Latitude, depth and time do not wrap. Track fields are day, idx4 and nvoxels. Request add_idx5_alias in Julia or AddIdx5Alias in MATLAB for legacy code.

See [the two archived events](../../notebooks/10_archived_events.ipynb) and [the boundary suite](../../validation/validate_seams.jl).

[Comparison protocol and results](../../docs/validation_report.md)

## Real-data walkthrough

[Southern Ocean date line](../../notebooks/15_dateline_tracks.ipynb) · Recover three events and rotate the grid to check longitude wrapping. [Julia](../../examples/example_volume.jl) · [MATLAB walkthrough](../../examples/matlab/15_dateline.md) · [MATLAB code](../../examples/example_volume.m)
