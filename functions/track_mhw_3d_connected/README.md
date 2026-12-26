# track_mhw_3d_connected

Join touching cells through longitude, latitude and time.

[Julia source](julia/track_mhw_3d_connected.jl) · [MATLAB source](matlab/track_mhw_3d_connected.m) · [Julia example](../../examples/example_connected.jl) · [MATLAB example](../../examples/example_connected.m) · [MATLAB walkthrough](../../examples/matlab/06_motion.md) · [Julia notebook](../../notebooks/06_direct_motion.ipynb) · [Tests](../../test/test_direct.jl)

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

## Method reference

[Scannell et al. (2024)](https://doi.org/10.1175/JTECH-D-23-0126.1) used the Python package [Ocetrac](https://github.com/ocetrac/ocetrac) to identify marine heatwaves through three-dimensional connectivity. ExtremeTracker applies the same idea directly to a daily binary mask. It skips the morphological filtering and minimum area screening used in that study. The 6- and 26-neighbor options are ExtremeTracker settings.

Scannell, H. A., Cai, C., Thompson, L., Whitt, D. B., Gagne, D. J., & Abernathey, R. P. (2024). [Spatiotemporal evolution of marine heatwaves globally](https://doi.org/10.1175/JTECH-D-23-0126.1). *Journal of Atmospheric and Oceanic Technology, 41*(12), 1247–1263.

## Real-data walkthrough

[Eastern tropical Pacific](../../notebooks/12_pacific_tracks.ipynb) · Track the same 61-day field by daily overlap and direct connectivity. [Julia](../../examples/example_pacific.jl) · [MATLAB walkthrough](../../examples/matlab/12_pacific.md) · [MATLAB code](../../examples/example_pacific.m)
