# Daily overlap of subsurface marine heatwaves

[Example 16 · MATLAB walkthrough](../../examples/matlab/16_dateline_overlap.md) · [Executed Julia notebook](../../notebooks/16_dateline_overlap.ipynb)

[Julia](julia/track_mhw_4d_overlap.jl) · [MATLAB](matlab/track_mhw_4d_overlap.m) · [Julia example](../../examples/example_4d_overlap.jl) · [MATLAB example](../../examples/example_4d_overlap.m)

Track three-dimensional objects from one day to the next on a regular longitude × latitude × depth × day grid. The method follows the **tracking stage** of [Sun et al. (2023), Nature Geoscience](https://doi.org/10.1038/s41561-023-01325-w) and their [Subsurface_MHW scripts](https://github.com/cindyisok/Subsurface_MHW/tree/171674a95e6d2bda4f1c43642a4ba6ed1dc1564f). These independent implementations start from a supplied binary mask. They omit temperature detection, correlation estimation and KNN smoothing.

## Input and output

Use daily records in chronological order. Fill missing **days** with a false slice to break a track. Exclude dry cells before tracking. For an intensity field where finite positive values denote events, use the conversions below. Pass an existing Boolean mask directly. The Julia function also accepts a four-dimensional `SparseMask`.

### Julia

```julia
using MHWTracking
mask = isfinite.(intensity) .& (intensity .> 0)
tracks, info = track_mhw_4d_overlap(mask; min_voxels=125, overlap_ratio=0.5,
                                   min_duration=5, periodic_lon=false)
```

### MATLAB

```matlab
setup_extremetracker
mask = isfinite(intensity) & intensity > 0;
[tracks,info] = track_mhw_4d_overlap(mask,'MinVoxels',125,'OverlapRatio',0.5, ...
    'MinDuration',5,'PeriodicLon',false);
```

Each track has one-based `day`, one-based column-major `idx4` for each occupied day and daily `nvoxels`. Track order follows creation. The columns of `info.daily` give input voxels, retained voxels after daily screening, active tracks, parents matching multiple objects, and objects claimed by multiple parents. These counts precede duration filtering. The code verifies that each retained voxel has exactly one owner.

## What the thresholds mean

1. Label each day independently using 26 spatial neighbours. Retain objects of at least `min_voxels` cells. The default of 125 follows the authors' region-count criterion. It depends on resolution. Set it to 1 to remove size screening. This implementation counts voxels without weighting by physical volume.
2. Link the previous footprint A and today's object B when their intersection divided by the smaller voxel count is at least `overlap_ratio`. A diagonal move without a shared voxel cannot link two days. A split can leave multiple branches under one track.
3. When several parents claim one object, first preserve the overlapping voxels. Allocate new voxels to the closest previous centroid in three-dimensional **index coordinates**. Check each share with 18-neighbour connectivity and try to move detached fragments to an adjacent parent. This step can change previous assignments. Equal distances favour the first eligible parent. A depth index counts like a horizontal index, even when physical spacing differs.
4. Retain tracks lasting at least `min_duration` days. There is no gap bridging.

Longitude is bounded by default as in the upstream scripts. Enable `periodic_lon` only on a complete cyclic axis. The extension joins seam contacts during labelling and fragment repair, unwraps longitude at the largest unoccupied interval for centroid calculations, and uses the shortest cyclic distance. For an object spanning all longitudes a unique unwrap may not exist. Latitude, depth and time remain bounded. Native LLC grids support [daily volume overlap](../track_mhw_4d_overlap_llc) and [direct connectivity](../track_mhw_4d_llc).

## Southern Ocean replay

Run `julia --project=. examples/example_4d_overlap.jl` from the project root or call `example_4d_overlap` after MATLAB setup. Both examples use the [19-day ECCOv4r4 excerpt](../../data/cases/README.md) on its full longitude axis with periodicity enabled. The mask contains complete records from three selected events. No additional smoothing is applied. The example tests regrouping of these records, not detection from raw ocean temperatures.

| Five-day minimum | Events | Retained records | Records per track |
|---|---:|---:|---|
| Direct 80-neighbour connectivity | 3 | 9,937 | 30, 1,103, 8,804 |
| Daily overlap, minimum 1 voxel | 4 | 9,937 | 30, 1,103, 3,038, 5,766 |
| Daily overlap, minimum 125 voxels | 1 | 8,764 | 8,764 |

The two smaller groups of 3,038 and 5,766 together account for the original 8,804 records. At 125 voxels, daily screening removes 651 occupied records and leaves a second track of 522 records that lasts only four days. The subsequent duration filter removes this track.

## Validation and provenance

The [Julia tests](../../test/test_overlap_4d.jl) and [MATLAB checks](../../validation/matlab/test_overlap_4d.m) use [reference labels](../../test/fixtures/sun_overlap_4d.mat) aligned with the stored indices in `dateline.mat`. Zero means a voxel failed daily size screening. We rotated longitude to 169.25–184.75°E with inactive margins and ran the authors' MATLAB and Python tracking stages at revision `171674a`. We replaced file I/O and fixed dimensions, selected the region-count thresholds 125 and 1, and kept short tracks for comparison. At each setting all event memberships matched after ignoring numerical IDs. The same checks passed for a seven-day temporary merger. A separate rotation check compares the bounded crop with the periodic grid.

The upstream script versions differ in component ordering and numerical details. Agreement on these cases does not establish identical behaviour for all ties, fragment repairs or simultaneous splits and mergers. The periodic extension is specific to ExtremeTracker.
