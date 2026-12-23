# track_mhw_3d_connected

Join touching cells through longitude, latitude and time.

[Julia source](julia/track_mhw_3d_connected.jl) · [MATLAB source](matlab/track_mhw_3d_connected.m) · [Julia example](../../examples/example_connected.jl) · [MATLAB example](../../examples/example_connected.m) · [MATLAB walkthrough](../../examples/matlab/08_motion.md) · [Julia notebook](../../notebooks/08_direct_motion.ipynb) · [Tests](../../test/test_direct.jl)

## Julia

```julia
tracks, info = track_mhw_3d_connected(mask; connectivity=26, min_duration=5)
```

## MATLAB

```matlab
[tracks,info] = track_mhw_3d_connected(mask,'Connectivity',26,'MinDuration',5);
```

## Interpretation

The first and last longitude columns touch. Latitude and time are bounded. Connectivity 6 permits one-axis steps. Connectivity 26 also permits diagonal motion, including across the seam. A path can persist even when daily footprints have no same-cell overlap.

Each track contains day, idx3 and nvoxels. Indices are one-based in the full column-major array. The duration threshold counts distinct mapped days. Time and MaskSize map local positions to a larger grid.

[Comparison protocol and results](../../docs/validation_report.md)

## Real-data walkthrough

[Eastern tropical Pacific](../../notebooks/14_pacific_tracks.ipynb) · Track the same 61-day field by daily overlap and direct connectivity. [Julia](../../examples/example_pacific.jl) · [MATLAB walkthrough](../../examples/matlab/14_pacific.md) · [MATLAB code](../../examples/example_pacific.m)
