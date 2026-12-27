# ExtremeTracker

## [Read the Wiki](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki) · [Get started](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Getting-started) · [Explore 17 examples](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Examples)

ExtremeTracker is a **MATLAB and Julia** toolbox for tracking marine heatwaves from daily binary masks.

- [Surface tracking (3D)](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Surface-tracking) uses daily patch overlap following [Sun et al. (2023)](https://doi.org/10.1016/j.pocean.2022.102947) or direct space–time connectivity as in the [Ocetrac](https://github.com/ocetrac/ocetrac) workflow described by [Scannell et al. (2024)](https://doi.org/10.1175/JTECH-D-23-0126.1).
- [Subsurface tracking (4D)](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Four-dimensional-tracking) supports direct connectivity and daily volume overlap on [regular grids](functions/track_mhw_4d_overlap) and [native ECCO LLC grids](functions/track_mhw_4d_overlap_llc). The overlap method follows [Sun et al. (2023)](https://doi.org/10.1038/s41561-023-01325-w).

The Wiki covers [input data](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Input-data), [smoothing and normalization](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Smoothing-and-normalization), and [validation](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Validation-and-troubleshooting). Each example pairs a MATLAB walkthrough with a Julia notebook.

## Examples

### Surface tracking in the eastern tropical Pacific

Both methods retain exactly the same cells on all 61 days. Daily overlap distinguishes **19 tracks**, while direct space–time connectivity groups them into **6 events**. Each color identifies a track or event within its panel.

![Daily maps for May and June 1997 show several distinct overlap tracks along the equator forming one connected event.](docs/figures/pacific_tracking.gif)

[MATLAB walkthrough](examples/matlab/12_pacific.md) · [Julia notebook](notebooks/12_pacific_tracks.ipynb)

### Spatial normalization of the Tasman Sea heatwave

Compare 31 days of the 230-day heatwave. Both `spn` views follow the event center with a fixed radius of **3,433 km**. Outside the black outline, **Event only** sets sea surface temperature anomalies to zero, while **With surroundings** retains the local anomalies. Gray marks missing data.

![The original Tasman Sea map and two synchronized views of the same heatwave. The center panel isolates the event and the right panel includes the surrounding ocean.](docs/figures/tasman_normalization.gif)

[MATLAB walkthrough](examples/matlab/05_tasman.md) · [Julia notebook](notebooks/05_tasman_sea_spn.ipynb)

### Four-dimensional tracking in the Southern Ocean

Two of the three events cross **180° longitude** (dashed line). Joining the grid across this boundary turns five fragments into three events. The map and latitude–depth view show each day's extent in solid colors and the full 19-day footprint in pale colors.

![Southern Ocean events in July and August 1995. The teal event crosses 180° and stays below the surface, while the blue event reaches the surface.](docs/figures/southern_ocean_4d.gif)

[MATLAB walkthrough](examples/matlab/13_dateline.md) · [Julia notebook](notebooks/13_dateline_tracks.ipynb)

Watch the same event under **direct connectivity and daily volume overlap** in two 3D animations. The [Southern Ocean](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Four-dimensional-tracking#southern-ocean-overlap) event contains two tracks at different depths. In the [North Atlantic](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Four-dimensional-tracking#north-atlantic-overlap), one of three tracks crosses an LLC tile boundary.

## Run MATLAB

From the repository root, run `setup_extremetracker`. The trackers require Image Processing Toolbox. [MATLAB quick start](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Getting-started#matlab)

## Run Julia

From the repository root, run `julia --project=. -e 'using Pkg; Pkg.instantiate()'`. The Julia package is named `MHWTracking`. [Julia quick start](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Getting-started#julia)

---

[Function reference](functions/README.md) · [Original MATLAB toolbox](https://github.com/ZijieZhaoMMHW/MHW_tracking) · [Attribution](NOTICE) · [GPL-3.0](LICENSE)
