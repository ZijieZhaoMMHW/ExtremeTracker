# ExtremeTracker

## [Read the Wiki](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki) · [Get started](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Getting-started) · [Explore 15 examples](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Examples)

ExtremeTracker is a **MATLAB and Julia** toolbox for tracking marine heatwaves from daily binary masks.

- [Surface tracking (3D)](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Surface-tracking) uses daily patch overlap following [Sun et al. (2023)](https://doi.org/10.1016/j.pocean.2022.102947) or direct space–time connectivity as in the [Ocetrac](https://github.com/ocetrac/ocetrac) workflow described by [Scannell et al. (2024)](https://doi.org/10.1175/JTECH-D-23-0126.1).
- [Subsurface tracking (4D)](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Four-dimensional-tracking) traces events through the water column over time on regular longitude–latitude grids and native ECCO LLC grids.

The Wiki covers [input data](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Input-data), [smoothing and normalization](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Smoothing-and-normalization), and [validation](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Validation-and-troubleshooting). Each example pairs a MATLAB walkthrough with a Julia notebook.

## Run MATLAB

From the repository root, run `setup_extremetracker`. The trackers require Image Processing Toolbox. [MATLAB quick start](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Getting-started#matlab)

## Run Julia

From the repository root, run `julia --project=. -e 'using Pkg; Pkg.instantiate()'`. The Julia package is named `MHWTracking`. [Julia quick start](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Getting-started#julia)

---

[Function reference](functions/README.md) · [Original MATLAB toolbox](https://github.com/ZijieZhaoMMHW/MHW_tracking) · [Attribution](NOTICE) · [GPL-3.0](LICENSE)
