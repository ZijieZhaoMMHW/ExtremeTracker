# convzz

Average a two-dimensional field over a reusable neighbor table.

[Julia source](julia/convzz.jl) · [MATLAB source](matlab/convzz.m) · [Julia example](../../examples/example_smoothing.jl) · [MATLAB example](../../examples/example_smoothing.m) · [MATLAB walkthrough](../../examples/matlab/09_smoothing.md) · [Julia notebook](../../notebooks/09_knn_smoothing.ipynb) · [Tests](../../test/test_auxiliary.jl)

## Julia

```julia
smooth = convzz(field, near, ocean)
```

## MATLAB

```matlab
smooth = convzz(field,near,ocean);
```

## Interpretation

All inputs have the same horizontal shape. The mask selects output centers. Neighbor values enter an unweighted mean with NaNs omitted. Set any unwanted land inputs to NaN first. Dry centers and neighborhoods without valid observations return NaN. Use grid_nearby_index for the original window or reuse neighbors from knn_smooth.

[Comparison protocol and results](../../docs/validation_report.md)

## Real-data walkthrough

[Coastal smoothing](../../notebooks/13_atlantic_neighbors.ipynb) · Reproduce a saved surface fraction and inspect one coastal neighborhood. [Julia](../../examples/example_atlantic.jl) · [MATLAB walkthrough](../../examples/matlab/13_atlantic.md) · [MATLAB code](../../examples/example_atlantic.m)
