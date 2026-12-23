# Normalize the 2015–2016 Tasman Sea heatwave

[MATLAB examples](README.md) · [Full MATLAB code](../example_tasman_spn.m) · [Julia notebook](../../notebooks/07_tasman_sea_spn.ipynb)

Start with the supplied 230-day track, follow its daily center and compare its SST anomaly at five stages. The observation window runs from 3 October 2015 to 19 May 2016.

Run the blocks in order from the repository root.

## Get the input files once

Run this command in a terminal from the repository root. Skip it if you already have the [original files](../../data/tasman_sea/README.md). In that case set `MHW_TASMAN_DATA_DIR` to their directory or place them in `data/tasman_sea`.

```sh
python3 examples/fetch_tasman.py
```

The script checks the downloaded files against a recorded manifest. This example uses `tracks_tas.mat`, `lonlat_used.mat` and `data_anom.mat`. The other two files belong to a separate global smoothing example.

## Keep only the event

```matlab
setup_extremetracker
[r,daily,stages] = example_tasman_spn(0);
disp([r size(daily{1},3) size(stages,3)])
assert(isequaln(stages(:,:,1),daily{1}(:,:,1)))
assert(isequaln(stages(:,:,5),daily{1}(:,:,230)))
```

![The Tasman Sea SST anomaly at five normalized stages with zeros outside each daily footprint.](figures/07_event.png)

The disk follows the daily center while the radius stays at **3,433.24 km**. The first anomaly slice matches absolute track day 12,329. The five positions in this local array are 1, 58.25, 115.5, 172.75 and 230. The middle field combines the observations on days 115 and 116.

## Keep the surrounding ocean

```matlab
[rFull,context,fullStages] = example_tasman_spn(1);
assert(abs(rFull-r)<1e-8)
assert(isequaln(fullStages(:,:,1),context{1}(:,:,1)))
disp([nnz(stages==0) nnz(fullStages==0)])
```

![The same five SST anomaly stages with surrounding ocean values retained.](figures/07_field.png)

The last line reports **40,708 exact zeros** in the five event-only stages and **none** in the full fields. These counts apply to the sampled arrays. The area of a polar grid cell varies with distance from the center, so counting zeros does not measure ocean area.

Compare the two middle disks at `t = 0.5`. Flag 0 sets samples outside the tracked boundary to zero. Flag 1 keeps the surrounding anomalies where the data support interpolation. White regions in the full field have no finite sample. Both plots use 0–5 °C for display. Values outside that scale remain in the arrays.

## Follow all 230 days

The five snapshots can hide short-lived changes. Open the [geographic animation](../../notebooks/animations/07_tasman_event.gif), then compare [event-only](../../notebooks/animations/07_tasman_norm0.gif) and [full-field](../../notebooks/animations/07_tasman_norm1.gif) views from the Julia gallery. These animations are included in the repository.

The [original MATLAB example](https://github.com/ZijieZhaoMMHW/MHW_tracking/blob/main/example.md) supplies the event. These runs explicitly disable spatial extrapolation. See the [reproduction guide](../../docs/tasman_sea_example.md) for full-event animations and comparisons.
