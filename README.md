# ExtremeTracker

Track marine heatwaves on regular longitude–latitude and tiled LLC ocean grids in **Julia and MATLAB**. Start with an event mask. Choose daily overlap to follow splits and merges, or connected components to follow continuous structures through space and time. Compare surface events on a common polar grid and five lifetime stages.

[MATLAB walkthroughs](examples/matlab/README.md) · [Julia notebooks](notebooks/README.md) · [Function guide](functions/README.md) · [Validation results](docs/validation_report.md) · [Tasman Sea walkthrough](docs/tasman_sea_example.md) · [JOSS draft](paper.md)

![Geographic snapshots and event-centered views of the 2015–2016 Tasman Sea event](docs/tasman_normalization.png)

## Start with real tracks

[Five worked cases](docs/field_cases.md) run offline from the included MAT files. The [daily track explorer](notebooks/explorer.html) runs in a browser after cloning. Scrub through dates, switch layers and compare the recovered IDs with native LLC tiles.

| Dataset | Question | MATLAB | Julia |
|---|---|---|---|
| Eastern tropical Pacific, May–June 1997 | How can two trackers retain the same cells and return 19 and 6 tracks? | [Compare identities](examples/matlab/14_pacific.md) | [Notebook 14](notebooks/14_pacific_tracks.ipynb) |
| Southern Ocean, July–August 1995 | Does moving the longitude seam change any track? | [Rotate a 4-D grid](examples/matlab/15_dateline.md) | [Notebook 15](notebooks/15_dateline_tracks.ipynb) |
| North Atlantic, March 1995 | Which two native tile cells connect a subsurface event? | [Inspect the LLC seam](examples/matlab/16_llc.md) | [Notebook 16](notebooks/16_llc_tracks.ipynb) |
| Western North Atlantic, July 2015 | Which wet neighbors enter a coastal average? | [Check the smoothing](examples/matlab/13_atlantic.md) | [Notebook 13](notebooks/13_atlantic_neighbors.ipynb) |
| Australia, January 2013 | Does peak intensity coincide with the midpoint of a heatwave? | [Normalize ERA5 anomalies](examples/matlab/17_australia.md) | [Notebook 17](notebooks/17_australia_era5.ipynb) |

![The same Pacific surface mask tracked by daily overlap and by direct connectivity](notebooks/figures/14_pacific_identities.png)

The rows use separate color keys. The first method preserves multiple identities through a merger. The second follows continuous paths through space and time. These counts describe the selected window only.

## Choose an event definition

| Input axes | Function | What links two cells? | MATLAB | Julia |
|---|---|---|---|---|
| Longitude, latitude, day | [track_mhw_3d](functions/track_mhw_3d) · MATLAB `mhwtrack` | Daily 8-connected patches with ≥50% overlap relative to the smaller patch | [Splits and merges](examples/matlab/01_overlap.md) · [731 real days](examples/matlab/02_surface.md) | [Notebook 01](notebooks/01_tracking_concepts.ipynb) · [Notebook 02](notebooks/02_real_3d.ipynb) |
| Longitude, latitude, day | [track_mhw_3d_connected](functions/track_mhw_3d_connected) | Direct 6- or 26-neighbor paths through time | [A moving cell](examples/matlab/08_motion.md) | [Notebook 08](notebooks/08_direct_motion.ipynb) |
| Longitude, latitude, depth, day | [track_mhw_4d_lonlat](functions/track_mhw_4d_lonlat) | 80 neighbors, including the longitude seam | [Regular 4-D](examples/matlab/03_lonlat.md) | [Notebook 03](notebooks/03_regular_4d.ipynb) |
| i, j, tile, depth, day | [track_mhw_4d_llc](functions/track_mhw_4d_llc) | 80 neighbors inside each tile and exact shared-vertex pairs across tiles | [LLC90](examples/matlab/04_llc.md) · [Corner contacts](examples/matlab/11_contacts.md) | [Notebook 04](notebooks/04_llc_seams.ipynb) · [Notebook 11](notebooks/11_corner_contacts.ipynb) |

Time and depth are bounded. Regular grids wrap the first axis from the last longitude back to the first. Use a complete zonal grid for that physical assumption. For a regional crop, add an inactive column at each longitude end and account for the index offset if the edges must remain separate. The bundled regional regression deliberately keeps the original periodic rule. LLC tile numbers never imply adjacency.

## Run Julia

Clone this repository and open a terminal at its root. The repository is named ExtremeTracker. The Julia package keeps its existing name `MHWTracking` and UUID so previous imports continue to work. Julia 1.12 was used for the recorded results.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=. examples/example_connected.jl
julia --project=. examples/example_replay.jl
```

```julia
using MHWTracking
mask = falses(12, 7, 6)
mask[[1,12], 4, :] .= true
tracks, audit = track_mhw_3d(mask, 0:30:330, -3:3, 1; return_audit=true)
direct, info = track_mhw_3d_connected(mask)
@assert length(tracks) == length(direct) == 1
@assert all(iszero, audit[:,3:6])
```

## Run MATLAB

Open the [MATLAB walkthroughs](examples/matlab/README.md) for runnable code, figures and expected results. Start MATLAB in the repository root. The tracking routines use Image Processing Toolbox. The original window smoother uses `nanmean` from Statistics and Machine Learning Toolbox. The reference runs used R2020a.

```matlab
setup_extremetracker
mask = false(12,7,6);
mask([1 12],4,:) = true;
[tracks,audit] = mhwtrack(mask,0:30:330,-3:3,1);
[direct,info] = track_mhw_3d_connected(mask);
assert(numel(tracks)==1 && numel(direct)==1)
walk_08_motion
```

## Prepare your data

The overlap tracker requires a binary mask. For the supplied `mhw_ts.mat`, finite positive values indicate heatwaves. In Julia use `isfinite.(a) .& (a .> 0)`. In MATLAB use `isfinite(a) & a>0`. Direct component routines treat any nonzero value, including NaN, as active. Apply the mask rule before calling them.

- **Surface tracking** returns day labels, paired longitude and latitude index lists, origin and split history. The optional seven-column ownership audit runs before the five-day lifetime filter.
- **Connected components** return occupied days, `nvoxels`, and one-based column-major `idx3`, `idx4` or `idx5` per day. For subsets, `time` and `mask_size` in Julia correspond to `Time` and `MaskSize` in MATLAB. Local slices define adjacency. Distinct mapped days define duration.
- **Smoothing** supports the original [angular window](functions/grid_nearby_index) and [neighborhood mean](functions/convzz), plus [spherical KNN](functions/knn_smooth). Smoothing is explicit. The tracker never smooths an input on its own.
- **Normalization** uses [spn](functions/spn) on surface tracks. Both package front ends default to no spatial extrapolation. To match the current upstream linear extrapolator exactly, choose `linear`, which requires MATLAB even when called from Julia. Normalized times 0 and 1 are the first and last observed days.

## Reproduce the examples

Each of the [15 examples](examples/README.md) has a [MATLAB walkthrough](examples/matlab/README.md) and a [Julia notebook](notebooks/README.md). The guides share the same steps and explanations. Compare the Pacific example in [MATLAB](examples/matlab/14_pacific.md) and [Julia](notebooks/14_pacific_tracks.ipynb) from the first data read to the final figure. All inputs except the full Tasman Sea example are included. The tiny 4-D fixtures replay two archived tracks without downloading the full archives. To fetch the five original Tasman Sea files from the author's repository, run `python3 examples/fetch_tasman.py`. The script verifies SHA-256 before installing each file. For local copies set `MHW_TASMAN_DATA_DIR`.

[Validation](docs/validation_report.md) includes exact event memberships and metadata, every daily audit entry, all 6,910 supplied LLC90 seam pairs, periodic-longitude controls and numerical field comparisons. [Performance measurements](docs/performance.md) describe the input and timing scope.

## Provenance and contribution

The MATLAB reference is [MHW_tracking](https://github.com/ZijieZhaoMMHW/MHW_tracking). For upstream temperature-threshold detection see [m_mhw1.0](https://github.com/ZijieZhaoMMHW/m_mhw1.0). See [NOTICE](NOTICE) for attribution and [LICENSE](LICENSE) for GPL-3.0 terms. When reporting differences, include a minimal mask, grid order, versions, arguments and the mismatching event or day. Please run the [validation checks](docs/validation_report.md) with changes to either language.
