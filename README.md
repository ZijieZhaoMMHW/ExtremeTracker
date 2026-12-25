# ExtremeTracker

## [Read the Wiki](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki) · [Get started](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Getting-started) · [Explore 15 examples](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Examples)

ExtremeTracker is a **MATLAB and Julia** toolbox for tracking marine heatwaves from daily binary masks.

- [Surface tracking (3D)](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Surface-tracking) follows patches through splits and mergers or groups cells connected across space and time.
- [Subsurface tracking (4D)](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Four-dimensional-tracking) traces events through the water column over time on regular longitude–latitude grids and native ECCO LLC grids.

The Wiki covers [input data](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Input-data), [smoothing and normalization](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Smoothing-and-normalization), and [validation](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Validation-and-troubleshooting). Each example pairs a MATLAB walkthrough with a Julia notebook.

## Run MATLAB

From the repository root, run `setup_extremetracker`. The trackers require Image Processing Toolbox. [MATLAB quick start](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Getting-started#matlab)

## Run Julia

From the repository root, run `julia --project=. -e 'using Pkg; Pkg.instantiate()'`. The Julia package is named `MHWTracking`. [Julia quick start](https://github.com/ZijieZhaoMMHW/ExtremeTracker/wiki/Getting-started#julia)

---

[Function reference](functions/README.md) · [Original MATLAB toolbox](https://github.com/ZijieZhaoMMHW/MHW_tracking) · [Attribution](NOTICE) · [GPL-3.0](LICENSE)
