# Daily volume overlap on the native LLC grid

[Example 17 · MATLAB walkthrough](../../examples/matlab/17_llc_overlap.md) · [Executed Julia notebook](../../notebooks/17_llc_overlap.ipynb)

[Julia](julia/track_mhw_4d_overlap_llc.jl) · [MATLAB](matlab/track_mhw_4d_overlap_llc.m) · [Julia example](../../examples/example_4d_overlap_llc.jl) · [MATLAB example](../../examples/example_4d_overlap_llc.m)

This extension of the [regular-grid overlap tracker](../track_mhw_4d_overlap) applies the daily matching rule of [Sun et al. (2023)](https://doi.org/10.1038/s41561-023-01325-w) to native LLC tiles. It starts with a binary mask and performs no regridding or smoothing. The seam handling and cross-tile distance rule are specific to ExtremeTracker.

## Track a mask

Arrange the data as **i × j × tile × depth × day**. LLC90 has 90 × 90 × 13 horizontal cells. Pass an existing binary mask directly, or convert an intensity field in which finite positive values denote events. Exclude dry cells. The following calls show the defaults.

### Julia

```julia
using MHWTracking
mask = isfinite.(intensity) .& (intensity .> 0)
tracks, info = track_mhw_4d_overlap_llc(mask; min_voxels=125,
    overlap_ratio=0.5, min_duration=5)
```

### MATLAB

```matlab
setup_extremetracker
mask = isfinite(intensity) & intensity > 0;
[tracks,info] = track_mhw_4d_overlap_llc(mask,'MinVoxels',125, ...
    'OverlapRatio',0.5,'MinDuration',5);
```

Julia also accepts a five-dimensional `SparseMask`. MATLAB uses `bwconncomp` from the Image Processing Toolbox. Each track contains one-based days in `day`, sorted global linear indices for each day in `idx5`, and the corresponding counts in `nvoxels`. The five columns of `info.daily` give the input count, retained count, active tracks, splitting parents and objects claimed by multiple parents. These diagnostics precede the final duration filter.

For a time window, pass `time` and `mask_size` in Julia or `Time` and `MaskSize` in MATLAB. Give the strictly increasing one-based day numbers and the full five-dimensional shape. A missing day or an empty day breaks continuity.

## How a track crosses a seam

1. On each day, label 26-connected 3-D volumes. Join cells from the [seam table](../../data/llc_grid) at equal depths or one depth level apart. Apply the size threshold to the joined volumes.
2. Link an earlier footprint A and a current volume B when the number of identical native voxels in both, divided by the smaller voxel count, reaches the threshold. A split can keep several branches under one parent. For neighboring voxels on different tiles, **A → A+B → B** can form one track. **A → B** alone has zero overlap. The [direct LLC tracker](../track_mhw_4d_llc) allows this latter space–time contact.
3. If several parents qualify, first assign shared voxels to their previous owners. For new voxels, choose the closest previous centroid. Within a single tile, use the regular index-space rule. Across tiles, average the unit vectors of the previous voxels using native XC and YC, then normalize the average. Divide horizontal chord distance by the median local one-cell spacing of the current object. Add its square to the squared depth-index difference. The first eligible parent wins a numerical tie.
4. Keep each parent's largest 18-connected fragment and try to transfer detached fragments to an adjacent parent. A shared edge permits a simultaneous depth step. A vertex-only contact requires the same depth during repair. Finally discard tracks shorter than the minimum duration.

The overlap fraction counts voxels equally. The cross-tile metric treats one depth level as one local horizontal grid step. It does not account for varying cell volumes or layer thicknesses.

## Reproduce the North Atlantic example

From the project root, run `julia --project=. examples/example_4d_overlap_llc.jl` or call `example_4d_overlap_llc` after MATLAB setup. Both scripts use the same [25-day ECCOv4r4 excerpt](../../data/cases/README.md) as Example 14 and withhold all archived labels. Lowering the daily size threshold to one exposes small objects on both sides of a seam. The minimum duration remains five days.

| Seam table | Minimum daily voxels | Tracks | Retained voxel-days |
|---|---:|---:|---:|
| Full LLC90 | 1 | 7 | 3,057 |
| Empty control | 1 | 8 | 3,057 |
| Full LLC90 | 125 | 1 | 2,131 |

The crossing track occupies tiles 3 and 11 and contains 1,050 voxel-days on days 3–21. The input contains only four selected direct-connectivity events. This exercise tests how the two methods group those records. See the [cross-language and seam checks](../../docs/validation_report.md#native-llc-daily-overlap).

## Other grids

Pass an undirected two-column matrix of horizontal index pairs as the second argument. Julia also accepts an `LLCTopology`. The one-based horizontal index is `i + ni*(j-1) + ni*nj*(tile-1)`. Use a 0 × 2 matrix to disable all seams.

On a custom grid, provide the shared-edge subset via `shared_edges` or `SharedEdges` for fragment repair. By default LLC90 uses the intersection with its bundled shared-edge table. Other grid sizes treat every supplied contact as a shared edge unless given the subset. Supply finite longitude and latitude arrays in degrees with shape i × j × tile using `xc`, `yc` or `XC`, `YC` for cross-tile mergers with new voxels. LLC90 loads its centers automatically.
