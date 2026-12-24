# The 2015–2016 Tasman Sea event

[MATLAB walkthrough](../examples/matlab/05_tasman.md) · [Open the executed notebook](../notebooks/05_tasman_sea_spn.ipynb) · [MATLAB code](../examples/matlab/code/walk_05_tasman.m) · [Julia code](../notebooks/05_tasman_sea_spn.jl) · [Original example](https://github.com/ZijieZhaoMMHW/MHW_tracking/blob/main/example.md)

The example follows one supplied surface event from 3 October 2015 to 19 May 2016. Its absolute days 12329–12558 use 1 January 1982 as day 1. The 400 × 160 × 230 anomaly array begins at day 12329. Preserve the original day labels and use the earliest event day to locate the first slice. There are 38 split records. The 144 × 72 global snapshot and wet mask belong to a separate smoothing example.

![Daily cell count and temperature history](../notebooks/figures/05_tasman_history.png)

## Obtain the original inputs

Run `python3 examples/fetch_tasman.py` from the repository root, or set `MHW_TASMAN_DATA_DIR` to the directory containing [all five files](../data/tasman_sea/README.md). The downloader checks every file against [the input manifest](../data/tasman_sea/input_manifest.json). Existing files with a different digest are preserved. The ocean mask comes from [the earlier upstream revision](https://github.com/ZijieZhaoMMHW/MHW_tracking/blob/c9933bb47cc76ba0890ec4e66defc73635e88597/data/ocean_idx.mat) because the later upstream file contains macOS metadata.

## Run the analysis

```sh
julia --project=. examples/example_tasman_spn.jl
```

```matlab
setup_extremetracker
[radius, daily, stages] = example_tasman_spn(0);
figure
[~, environment, stages_with_environment] = example_tasman_spn(1);
```

The radius of 3,433.24 km is fixed across days. The center follows the event. Each map samples a polar disk with 100 radial and 100 angular positions. Rows are radii and columns are angles. Plot the returned unit coordinates to avoid distorting the disk. A field at normalized time t uses position 1 + 229t in the observed daily sequence. Interpolate between the two bounding fields only when the position is fractional. The five stages therefore sample days 1, 58.25, 115.5, 172.75 and 230.

![Normalized SST anomaly under both footprint modes](../notebooks/figures/05_tasman_normalized_time.png)

[Event footprint](../notebooks/animations/05_tasman_event.gif) · [Event-only normalization](../notebooks/animations/05_tasman_norm0.gif) · [Surrounding field](../notebooks/animations/05_tasman_norm1.gif)

## Select the spatial extrapolator

Both ExtremeTracker entry points use `none` by default. The reference [spn.m](https://github.com/ZijieZhaoMMHW/MHW_tracking/blob/cc36f494930b023dcdeed8f0476cd9e599877cc4/codes/spn.m) uses `linear`. MATLAB estimates boundary gradients for [linear extrapolation](https://www.mathworks.com/help/matlab/math/scattered-data-extrapolation.html). To retain that exact behavior, Julia passes the input through temporary MAT files to a local MATLAB batch process. Use `spn(tracks, lon, lat, anomaly, 1; extrap_method=:linear)` in Julia or `spn(tracks,lon,lat,anomaly,1,1,100,'linear')` in MATLAB.

Set `MATLAB_BIN` to the MATLAB executable when it is outside PATH. Older Intel MATLAB on Apple silicon can also need `MATLAB_ARCH=-maci64`. The default native Julia calculation needs neither setting. A positive `buffer_km` expands the source region without changing the sampled radius. [Notebook 10](../notebooks/10_spn_dateline.ipynb) demonstrates this difference.

## Refresh the plots

Run `julia --project=notebooks validation/make_figure.jl` after [setting up the notebook environment](../notebooks/README.md). The script saves the [Tasman Sea figure](tasman_normalization.png) in `docs/` and leaves the original paper figure untouched. Cached numerical results include a fingerprint of the event, anomaly, coordinates and Julia source. Set `MHW_TASMAN_RECOMPUTE=1` to ignore the cache and `MHW_TASMAN_RENDER_GIFS=1` to regenerate the three animations in notebook 05.
