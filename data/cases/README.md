# Inputs for the five field cases

The [worked examples](../../docs/field_cases.md) need only these MAT files and the bundled LLC seam table. They contain processed data. All indices are one-based in MATLAB column-major order. [SHA256SUMS](SHA256SUMS) covers the five inputs. To verify them run `shasum -a 256 -c SHA256SUMS` in this directory.

| File | Source and dimensions | Contents |
|---|---|---|
| [atlantic.mat](atlantic.mat) | ECCOv4r4 surface, 1 July 2015, 60 × 48 | `lon` in degrees east, `lat` in degrees north, `wet`, binary `raw`, a 3° full-grid `window_reference` and `date` |
| [pacific.mat](pacific.mat) | ECCOv4r4 surface, 1 May – 30 June 1997, 120 × 80 × 61 | `lon`, `lat`, binary `mask` and `start`. No original labels |
| [dateline.mat](dateline.mat) | ECCOv4r4 regular grid, 17 July – 4 August 1995, 720 × 33 × 16 × 19 | 9,937 records from three selected 99th-percentile tracks |
| [llc.mat](llc.mat) | ECCOv4r4 LLC90, 2–26 March 1995, 90 × 90 × 13 × 8 × 25 | 3,057 records from four selected 99th-percentile tracks |
| [australia_2013.mat](australia_2013.mat) | ERA5, 4–16 January 2013, 140 × 91 × 13 | Original public track, cropped daily 2 m air temperature anomalies, area in km², coordinates and track identifier |

## How the extracts were made

The ECCO inputs are example subsets of the authors' processed [ECCO Version 4 Release 4](https://www.ecco-group.org/) products. Their ocean state inputs come from a state estimate. The event masks, tracks and smoothing are derived products.

* The Atlantic snapshot is a half-degree window from 282° to 312°E and 27° to 51°N, specified by its edges. The wet flag comes from the source record's valid-ocean convention. The archived presence agrees with finite positive intensity throughout the excerpt. The outer three rows and columns supply neighboring cells for the 3° window. KNN searches only the local set of wet centers.
* The Pacific mask is the union of occupied cells from a stored regional surface label field. The original 3° wet-window fraction was thresholded at 0.5. Both historical label sets produced the same binary input. Longitude edges are 225° and 285°E, latitude edges are 20°S and 20°N. The example reruns tracking with a five-day filter in this window.
* In each 4-D file, `dims` gives the local mask shape. `indices` contains sorted occupied indices across all selected events. The aligned vectors `lon` and `lat` locate each occupied horizontal center. The separate `depth` vector gives positive level-center depths in meters. `start` gives the first date of the combined window. Consecutive dates are one day apart. `member` contains local group numbers for checking the answer after tracking. Do not pass it to either tracker.
* Each selected track contributes its complete voxel list. Horizontal longitude indices stay unchanged on the regular grid. Latitude is trimmed with one empty row at each end. LLC retains every native horizontal dimension and uses [the supplied topology](../llc_grid). Depth and time shift by a common offset within each file. Only the selected tracks are present. Empty cells outside those tracks say nothing about other events in the archive.
* The [Australian example](https://github.com/ZijieZhaoMMHW/MHW_tracking/tree/cc36f494930b023dcdeed8f0476cd9e599877cc4/examples/AustraliaHW) is the original public file, Git blob `93fc5d927c12c986c649098fe0a60a4fd196b41e`. Contains modified Copernicus Climate Change Service information from [ERA5](https://doi.org/10.24381/cds.adbb2d47). Daily UTC anomalies use a 1982–2014 seasonal climatology. The first track day is counted from 1 January 1982. The anomaly cube begins at the event onset. Only day, xloc and yloc are available in this track.

The separate [MATLAB fixtures](../../test/fixtures) store results computed on these excerpts. The package does not require the source archives, external accounts or remote downloads for these cases.
