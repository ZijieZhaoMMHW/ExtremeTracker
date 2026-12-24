# grid_nearby_index

Build a rectangular coordinate window around each grid center.

[Julia source](julia/grid_nearby_index.jl) · [MATLAB source](matlab/grid_nearby_index.m) · [Julia example](../../examples/example_smoothing.jl) · [MATLAB example](../../examples/example_smoothing.m) · [MATLAB walkthrough](../../examples/matlab/07_smoothing.md) · [Julia notebook](../../notebooks/07_knn_smoothing.ipynb) · [Tests](../../test/test_auxiliary.jl)

## Julia

```julia
near = grid_nearby_index(lon, lat, 2.5)
```

## MATLAB

```matlab
near = grid_nearby_index(lon,lat,2.5);
```

## Interpretation

Use longitude in [0,360) and latitude in degrees. The third argument is the half-width in both coordinates. A half-width of 2.5° gives a full 5° window. Longitude wraps and latitude is clipped. Each cell contains one-based indices in the MATLAB meshgrid traversal order. Supply the result to convzz. Angular windows differ in physical area with latitude.

[Comparison protocol and results](../../docs/validation_report.md)

## Real-data walkthrough

[Coastal smoothing](../../notebooks/11_atlantic_neighbors.ipynb) · Reproduce a saved surface fraction and inspect one coastal neighborhood. [Julia](../../examples/example_atlantic.jl) · [MATLAB walkthrough](../../examples/matlab/11_atlantic.md) · [MATLAB code](../../examples/example_atlantic.m)
