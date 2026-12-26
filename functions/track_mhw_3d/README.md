# track_mhw_3d

Track surface events by daily patch overlap.

[Julia source](julia/track_mhw_3d.jl) · [MATLAB source](matlab/mhwtrack.m) · [Julia example](../../examples/example_3d.jl) · [MATLAB example](../../examples/example_3d.m) · [MATLAB walkthrough](../../examples/matlab/02_surface.md) · [Julia notebook](../../notebooks/02_real_3d.ipynb) · [Tests](../../test/test_tracking_3d.jl)

## Julia

```julia
tracks, audit = track_mhw_3d(mask, lon, lat, 4; return_audit=true)
```

## MATLAB

```matlab
[tracks,audit] = mhwtrack(mask,lon,lat,4);
```

## Interpretation

Use a binary longitude × latitude × day array. Both versions reject unmasked missing values. The last argument sets the minimum daily size in cells. The default link threshold is half the smaller patch, with a five-day lifetime filter. Splits retain their parent. At merges, old intersections have priority, followed by centroid distances and fragment reassignment. Longitude wraps and latitude stops at the grid edge.

Each track has day, xloc, yloc, ori_day, ori_order, split_num and split_day. Audit columns are expected cells, assigned cells, duplicates within a track, duplicates across tracks, missing cells, unexpected cells and active tracks. Ownership checks run before lifetime filtering. Julia also accepts min_duration and overlap_ratio overrides. Use their defaults for comparison.

[Comparison protocol and results](../../docs/validation_report.md)

## Method reference

The daily overlap method builds on [Sun et al. (2023)](https://doi.org/10.1016/j.pocean.2022.102947). ExtremeTracker links patches on consecutive days using the fraction of the smaller patch that they share.

Sun, D., Jing, Z., Li, F., & Wu, L. (2023). [Characterizing global marine heatwaves under a spatio-temporal framework](https://doi.org/10.1016/j.pocean.2022.102947). *Progress in Oceanography, 211*, 102947.

## Real-data walkthrough

[Eastern tropical Pacific](../../notebooks/12_pacific_tracks.ipynb) · Track the same 61-day field by daily overlap and direct connectivity. [Julia](../../examples/example_pacific.jl) · [MATLAB walkthrough](../../examples/matlab/12_pacific.md) · [MATLAB code](../../examples/example_pacific.m)
