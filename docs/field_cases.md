# Seven real-data walkthroughs

Start with a question about the algorithm. Each case includes a processed input, MATLAB and Julia scripts, an executed notebook and a check against MATLAB. All five inputs together occupy about 520 KiB. See [input fields and provenance](../data/cases/README.md) and [validation](validation_report.md).

**Explore the tracks offline.** Open [explorer.html](../notebooks/explorer.html) from your local copy. Select a date or press Play. Switch between the Pacific surface data, the date line and LLC90. The 4-D examples also let you choose a depth. GitHub displays the source of HTML files, so use the notebook links below for a browser preview on GitHub.

## 1. How can two definitions retain the same cells and return different tracks?

[MATLAB walkthrough](../examples/matlab/12_pacific.md) · [Pacific notebook](../notebooks/12_pacific_tracks.ipynb) · [Julia code](../notebooks/12_pacific_tracks.jl) · [MATLAB code](../examples/matlab/code/walk_12_pacific.m)

Start from a 61-day binary surface field. Insert an inactive column at each longitude edge so that the ends of the regional crop cannot touch. Compare daily patch overlap with 6- and 26-neighbor paths. Audit ownership before filtering, then inspect the retained sets. The two direct partitions coincide here. The daily overlap method preserves 19 identities within six connected components. Both remove 61 of the 199,131 active cell-days under the five-day rule. These counts apply only to this cropped observation window.

The main calls in the [Julia script](../examples/example_pacific.jl) use the same longitude padding and time window. To compare footprints, convert both lists into label arrays before testing which cells are positive.

```julia
using MHWTracking
include("examples/example_pacific.jl")
p = example_pacific()
tracks, audit = track_mhw_3d(p.mask, p.lon, p.lat, 1; return_audit=true)
paths, info = track_mhw_3d_connected(p.mask; connectivity=26)
@assert (labels(tracks, size(p.mask)) .> 0) == (labels(paths, size(p.mask)) .> 0)
```

![Overlap identities inside direct components, with split markers](../notebooks/figures/12_pacific_lifetimes.png)

**Try it.** Use day 40 in the explorer. Follow the same areas through the following three dates. A continuous region can contain several overlap identities. Navigate to [notebook 06](../notebooks/06_direct_motion.ipynb) for a minimal case in which the two direct connectivities disagree.

## 2. Does moving the date line change the event?

[MATLAB walkthrough](../examples/matlab/13_dateline.md) · [Southern Ocean notebook](../notebooks/13_dateline_tracks.ipynb) · [Julia code](../notebooks/13_dateline_tracks.jl) · [MATLAB code](../examples/matlab/code/walk_13_dateline.m)

Mix three complete selected tracks into one binary volume. A bounded search finds five fragments. Connecting the longitude ends produces three events. Rotate longitude by 360 grid columns, track again, invert the rotation, then compare every occupied index. The two results agree. The maps use a continuous longitude axis so the event remains visible on both sides of 180°.

A sparse mask lets Julia process the occupied indices directly. The archive grouping enters the comparison after tracking.

```julia
using MHWTracking, MAT
f = matread("data/cases/dateline.mat")
dims = Tuple(Int.(vec(f["dims"])))
idx = Int.(vec(f["indices"]))
tracks, info = track_mhw_4d_lonlat(SparseMask(dims, idx))
group = vec(f["member"])
@assert event_partition(tracks) == sort([idx[group .== i] for i in unique(group)])
```

![One event on both sides of the date line with daily voxel counts](../notebooks/figures/13_dateline_history.png)

**Try it.** Select 28 July and compare a single layer with the full column. A column contributes one point on a projected map and can contribute many voxels to the daily count.

## 3. What connects two LLC tiles below the surface?

[MATLAB walkthrough](../examples/matlab/14_llc.md) · [Native LLC notebook](../notebooks/14_llc_tracks.ipynb) · [Julia code](../notebooks/14_llc_tracks.jl) · [MATLAB code](../examples/matlab/code/walk_14_llc.m)

Track four selected subsurface events on the native grid. Withhold the seam table to isolate five tile components. Restore it to recover the four original groups. Inspect an occupied pair across tiles 3 and 11 with both native indices, layer depths and dates. The maps retain the original cell centers.

MATLAB can load the compact input into a logical array. Leave `member` out of the call.

```matlab
setup_extremetracker
s = load(fullfile('data','cases','llc.mat'));
mask = false(double(s.dims));
mask(s.indices) = true;
[tracks,info] = track_mhw_4d_llc(mask,load_seam_edges());
assert(info.n_tile_components==5 && numel(tracks)==4)
```

![Native centers of four LLC tracks and their occupied depths](../notebooks/figures/14_llc_volumes.png)

**Try it.** Select 10 March, then compare event color and tile color at the western end of the largest footprint. The tile boundary can be hard to see when one tile contributes only a few centers.

The two 4-D examples evaluate grouping, indexing and boundary logic on the supplied events. They do not evaluate detection from temperature or recover the surrounding archive.

## 4. Does a 3° window always contain 49 wet centers?

[MATLAB walkthrough](../examples/matlab/11_atlantic.md) · [Atlantic notebook](../notebooks/11_atlantic_neighbors.ipynb) · [Julia code](../notebooks/11_atlantic_neighbors.jl) · [MATLAB code](../examples/matlab/code/walk_11_atlantic.m)

Reproduce the saved full-grid average on the interior of the crop. A 7 × 7 coordinate window can contain fewer than 49 wet centers near a coast. Compare its result to the 49 nearest available wet centers by spherical distance, using a 0.5 threshold. Decisions differ at 18 of 1,831 wet interior points on this date. The KNN candidates are restricted to the supplied window.

![Window and spherical nearest wet neighbors at a changed decision](../notebooks/figures/11_neighbor_decision.png)

**Try it.** Inspect how many neighbors remain if dry centers are removed. Treat dry centers as missing and inactive wet cells as zero when calculating the fraction.

## 5. When does an Australian heatwave peak?

[MATLAB walkthrough](../examples/matlab/15_australia.md) · [ERA5 notebook](../notebooks/15_australia_era5.ipynb) · [Julia code](../notebooks/15_australia_era5.jl) · [MATLAB code](../examples/matlab/code/walk_15_australia.m)

The [upstream atmospheric example](https://github.com/ZijieZhaoMMHW/MHW_tracking/tree/cc36f494930b023dcdeed8f0476cd9e599877cc4/examples/AustraliaHW) includes an existing track and daily air temperature anomalies. Reconstruct the occupied pixels, check connectivity and integrate the anomaly over their area each day. Normalize the field around the moving center using a disk of radius 2R. For this event the peak falls on 7 January 2013, three days before the midpoint.

![Australian air temperature anomalies in geographic and event-centered coordinates](../notebooks/figures/15_australia_moving_disk.png)

**Try it.** Compare stages two and three. With 13 daily observations, the five stages land exactly on days 1, 4, 7, 10 and 13. Other track lengths can require temporal interpolation.

## 6. Why does one connected event have two overlap tracks?

[MATLAB walkthrough](../examples/matlab/16_dateline_overlap.md) · [Julia notebook](../notebooks/16_dateline_overlap.ipynb) · [Short MATLAB script](../examples/example_4d_overlap.m) · [Short Julia script](../examples/example_4d_overlap.jl)

Revisit the Southern Ocean mask from Example 13. Compare one connected event of 8,804 voxel-days with its two overlap tracks of 5,766 and 3,038 voxel-days. Both start on 22 July with fewer than 125 voxels. Lower the daily minimum to one to see how they meet at depth on 28 July, then restore the default and compare identities.

![A section along 60.75°S and the daily sizes of two overlap tracks](../notebooks/figures/16_dateline_depth.png)

## 7. How much of a track lies across an LLC seam?

[MATLAB walkthrough](../examples/matlab/17_llc_overlap.md) · [Julia notebook](../notebooks/17_llc_overlap.ipynb) · [Short MATLAB script](../examples/example_4d_overlap_llc.m) · [Short Julia script](../examples/example_4d_overlap_llc.jl)

Use the same 25 days as Example 14 and keep the original LLC grid. The largest connected event contains three overlap tracks. On 13 March two of them occupy the layer centered at 814.47 m. Four cells lie across the seam on tile 11. Disable the seam table and compare every occupied index. Across the whole excerpt that change increases the track count from seven to eight with the daily minimum set to one.

![The layer centered at 814.47 m on 13 March, grouped by connectivity and overlap](../notebooks/figures/17_llc_maps.png)

## Run the examples

The two overlap comparisons reuse the original excerpts and need no extra data. Run `julia --project=. examples/example_4d_overlap.jl` and `julia --project=. examples/example_4d_overlap_llc.jl` for the summaries. In MATLAB run `setup_extremetracker` followed by `render_matlab_examples([],[16 17])` to export all four figures.

Run Julia from the repository root after installing the [package dependencies](../README.md#run-julia). Each function returns its intermediate results for inspection. The Julia scripts print checks when launched directly. The notebooks supply figures.

```julia
using MHWTracking
include("examples/example_pacific.jl")
include("examples/example_volume.jl")
include("examples/example_atlantic.jl")
include("examples/example_australia.jl")
p = example_pacific()
south = example_volume("dateline")
north = example_volume("llc")
a = example_atlantic()
hw = example_australia()
@assert (p.byday .> 0) == (p.bypath .> 0)
```

Run MATLAB at the same root. Each example displays a figure by default. Append `false` as the last argument to skip display.

```matlab
setup_extremetracker
p = example_pacific();
south = example_volume('dateline');
north = example_volume('llc');
a = example_atlantic();
hw = example_australia();
assert(isequal(p.byDay>0,p.byPath>0))
```

To refresh only these MATLAB outputs run `case_references` after setup. Run `julia --project=. -e 'using Pkg; Pkg.test()'` to compare both implementations. The [offline explorer builder](../notebooks/build_explorer.py) uses Python with NumPy and SciPy to encode the checked MATLAB labels. Run `python3 notebooks/build_explorer.py` after refreshing the fixtures. Display coordinates are rounded to four decimal places only in the viewer.
