# track_mhw_4d_llc

Track connected volumes across LLC tiles.

[Julia source](julia/track_mhw_4d_llc.jl) · [MATLAB source](matlab/track_mhw_4d_llc.m) · [Julia example](../../examples/example_4d_llc.jl) · [MATLAB example](../../examples/example_4d_llc.m) · [MATLAB walkthrough](../../examples/matlab/04_llc.md) · [Julia notebook](../../notebooks/04_llc_seams.ipynb) · [Tests](../../test/test_tracking_4d.jl)

## Julia

```julia
tracks, info = track_mhw_4d_llc(mask, load_seam_edges(); min_duration=5)
```

## MATLAB

```matlab
[tracks,info] = track_mhw_4d_llc(mask,'MinDuration',5);
```

## Interpretation

Input dimensions are i × j × tile × depth × time. The four physical axes have full adjacency inside a tile. Only the supplied horizontal pairs permit movement between tiles, with depth and time differences at most one. Track fields are day, idx5 and nvoxels.

Both languages default to the [LLC90 shared-vertex table](../../data/llc_grid/README.md). For another grid pass its N × 2 matrix as the second argument. Julia also accepts a reusable LLCTopology. See [corner contacts](../../notebooks/09_corner_contacts.ipynb) and [the two archived events](../../notebooks/08_archived_events.ipynb).

[Comparison protocol and results](../../docs/validation_report.md)

## Real-data walkthrough

[Subsurface North Atlantic](../../notebooks/14_llc_tracks.ipynb) · Recover four native LLC events and trace a contact between tiles 3 and 11. [Julia](../../examples/example_volume.jl) · [MATLAB walkthrough](../../examples/matlab/14_llc.md) · [MATLAB code](../../examples/example_volume.m)
