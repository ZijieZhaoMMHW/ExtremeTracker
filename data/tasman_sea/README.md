# Original Tasman Sea example inputs

These are the five MAT files supplied for the author's [original example](https://github.com/ZijieZhaoMMHW/MHW_tracking/blob/main/example.md). The local copies were verified byte-for-byte with the supplied files. `input_manifest.json` records SHA256 hashes and byte sizes. Large MAT inputs are excluded from Git; retain or distribute them separately when sharing the package.

| File | Variable | Type and dimensions | Use |
|---|---|---|---|
| tracks_tas.mat | tracks | MATLAB scalar struct; 230 days; 38 split records | Original tracked event |
| lonlat_used.mat | lon_used, lat_used | Float64, 400×1 and 160×1 | Longitude/latitude coordinates |
| data_anom.mat | data_anom | Float64, 400×160×230 | SST anomaly in °C, as documented by the author |
| snaps.mat | snaps | Float64, 144×72 | Separate global smoothing example |
| ocean_idx.mat | ocean_idx | Logical, 144×72 | Ocean centers for that global example |

The Tasman Sea event occupies absolute days 12329–12558. With the original 1982-01-01 origin, these are 2015-10-03 through 2016-05-19. The anomaly array starts at the first event day; it is not the full 1982–2020 time series. Julia reads the arrays without transposing them. MATLAB cell arrays become daily Julia coordinate vectors, retaining one-based indices and order.

`snaps` and `ocean_idx` use a separate 2.5° global grid: longitude 1.25:2.5:358.75 and latitude −88.75:2.5:88.75. They must not be used as a land mask for the 400×160 Tasman Sea data.

Run `python3 examples/fetch_tasman.py` from the repository root to retrieve the verified files, or set `MHW_TASMAN_DATA_DIR` to another directory containing them. See [notebook 05](../../notebooks/05_tasman_sea_spn.ipynb) and [the reproduction guide](../../docs/tasman_sea_example.md).
