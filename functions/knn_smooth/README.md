# knn_smooth

Average the k nearest ocean centers on a sphere.

[Julia source](julia/knn_smooth.jl) · [MATLAB source](matlab/knn_smooth.m) · [Julia example](../../examples/example_smoothing.jl) · [MATLAB example](../../examples/example_smoothing.m) · [MATLAB walkthrough](../../examples/matlab/09_smoothing.md) · [Julia notebook](../../notebooks/09_knn_smoothing.ipynb) · [Tests](../../test/test_direct.jl)

## Julia

```julia
smooth, near = knn_smooth(field, lon, lat, ocean, 9)
```

## MATLAB

```matlab
[smooth,near] = knn_smooth(field,lon,lat,ocean,9);
```

## Interpretation

Use a longitude × latitude field with coordinate vectors in degrees and a binary ocean mask. The target is first. Spherical distances are ranked by haversines rounded to 1e-12, with ties resolved by one-based linear index. Up to k wet points are selected before NaNs are omitted. Dry targets stay NaN.

The search compares every wet target to all wet centers. Reuse the returned table with convzz for later time steps on a fixed grid. A fixed k does not impose a fixed physical radius.

[Comparison protocol and results](../../docs/validation_report.md)

## Real-data walkthrough

[Coastal smoothing](../../notebooks/13_atlantic_neighbors.ipynb) · Reproduce a saved surface fraction and inspect one coastal neighborhood. [Julia](../../examples/example_atlantic.jl) · [MATLAB walkthrough](../../examples/matlab/13_atlantic.md) · [MATLAB code](../../examples/example_atlantic.m)
