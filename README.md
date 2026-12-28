# ExtremeTracker

## [Read the Wiki](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki) · [Get started](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Getting-started) · [Explore 17 examples](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Examples)

ExtremeTracker is a **MATLAB and Julia** toolbox for tracking marine heatwaves from daily binary masks.

- [Surface tracking (3D)](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Surface-tracking) uses daily patch overlap following [Sun et al. (2023)](https://doi.org/10.1016/j.pocean.2022.102947) or direct space–time connectivity as in the [Ocetrac](https://github.com/ocetrac/ocetrac) workflow described by [Scannell et al. (2024)](https://doi.org/10.1175/JTECH-D-23-0126.1).
- [Subsurface tracking (4D)](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Four-dimensional-tracking) supports direct connectivity and daily volume overlap on [regular grids](functions/track_mhw_4d_overlap) and [native ECCO LLC grids](functions/track_mhw_4d_overlap_llc). The overlap method follows [Sun et al. (2023)](https://doi.org/10.1038/s41561-023-01325-w).

The Wiki covers [input data](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Input-data), [smoothing and normalization](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Smoothing-and-normalization), and [validation](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Validation-and-troubleshooting). Each example pairs a MATLAB walkthrough with a Julia notebook.

## Citation

We are preparing a paper describing ExtremeTracker. In the meantime, please cite the software version you used.

> Zhao, Z., & ExtremeTracker contributors. (2026). *ExtremeTracker* (Version 0.1.0) [Computer software]. [GitHub](https://github.com/ZijieZhaoMMHW/ExtremeTracker/releases/tag/v0.1.0).

Select **Cite this repository** in the GitHub sidebar to copy the [citation](CITATION.cff) in APA or BibTeX format. If you used a development version, include the commit hash.

## Examples

### Surface tracking in the eastern tropical Pacific

Both methods retain exactly the same cells on all 61 days. Daily overlap distinguishes **19 tracks**, while direct space–time connectivity groups them into **6 events**. Each color identifies a track or event within its panel.

![Daily maps for May and June 1997 show several distinct overlap tracks along the equator forming one connected event.](docs/figures/pacific_tracking.gif)

[MATLAB walkthrough](examples/matlab/12_pacific.md) · [Julia notebook](notebooks/12_pacific_tracks.ipynb)

### Spatial normalization of the Tasman Sea heatwave

Compare 31 days of the 230-day heatwave. Both `spn` views follow the event center with a fixed radius of **3,433 km**. Outside the black outline, **Event only** sets sea surface temperature anomalies to zero, while **With surroundings** retains the local anomalies. Gray marks missing data.

![The original Tasman Sea map and two synchronized views of the same heatwave. The center panel isolates the event and the right panel includes the surrounding ocean.](docs/figures/tasman_normalization.gif)

[MATLAB walkthrough](examples/matlab/05_tasman.md) · [Julia notebook](notebooks/05_tasman_sea_spn.ipynb)

### Four-dimensional tracking in ECCOv4r4

Each animation shows the same cells under two tracking rules. Direct connectivity groups them into one event on the left. Daily volume overlap follows separate tracks on the right. Both examples use a daily minimum of one voxel to keep all cells.

#### Southern Ocean · Regular grid

Follow **two tracks** across the date line (dashed). On 28 July, the orange track lies entirely beneath the teal one. Only the depth view reveals both.

![A single blue Southern Ocean event on the left corresponds to two tracks that meet near 95 m depth on the right.](notebooks/animations/16_dateline_overlap.gif)

[MATLAB walkthrough](examples/matlab/16_dateline_overlap.md) · [Julia notebook](notebooks/16_dateline_overlap.ipynb) · [Wiki](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Four-dimensional-tracking#southern-ocean-overlap)

#### North Atlantic · Native LLC grid

Follow **three tracks** at depth. From 7 to 17 March, the orange track spans tiles 3 and 11 across the dashed boundary at 38°W.

![One connected North Atlantic event on the left and three overlap tracks on the right, with the orange track crossing an LLC tile boundary.](notebooks/animations/17_llc_overlap.gif)

[MATLAB walkthrough](examples/matlab/17_llc_overlap.md) · [Julia notebook](notebooks/17_llc_overlap.ipynb) · [Wiki](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Four-dimensional-tracking#north-atlantic-overlap)

## Run MATLAB

From the repository root, run `setup_extremetracker`. The trackers require Image Processing Toolbox. [MATLAB quick start](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Getting-started#matlab)

## Run Julia

From the repository root, run `julia --project=. -e 'using Pkg; Pkg.instantiate()'`. The Julia package is named `MHWTracking`. [Julia quick start](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Getting-started#julia)

---

[Function reference](functions/README.md) · [Original MATLAB toolbox](https://github.com/ZijieZhaoMMHW/MHW_tracking) · [Attribution](NOTICE) · [GPL-3.0](LICENSE)
