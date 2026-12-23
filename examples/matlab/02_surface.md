# Track 731 days of surface heatwaves

[MATLAB examples](README.md) · [Full MATLAB code](../example_3d.m) · [Julia notebook](../../notebooks/02_real_3d.ipynb)

Start from a numeric 400 × 160 × 731 field and turn it into a logical event mask. The grid vectors and field are bundled at the repository root.

Run the blocks in order from the repository root.

## Prepare the input

```matlab
setup_extremetracker
a = load('mhw_ts.mat','mhw_ts');
g = load('lonlatoi.mat','lon_used','lat_used');
mask = isfinite(a.mhw_ts) & a.mhw_ts>0;
assert(isequal(size(mask),[400 160 731]) && nnz(mask)==1823266)
clear a
```

Here a finite positive value denotes an active cell. NaN, zero and negative values are inactive. A direct cast to `logical` would mishandle the missing values. Use this rule only for inputs with the same convention.

## Run the overlap tracker

```matlab
[tracks,audit] = mhwtrack(mask,g.lon_used,g.lat_used,4);
assert(numel(tracks)==4277 && isequal(size(audit),[731 7]))
assert(~any(any(audit(:,3:6))))
disp([numel(tracks) max(audit(:,7))])
```

![Fraction of active days at each ocean grid point and the daily number of active tracks before duration filtering.](figures/02_surface.png)

The map uses `mean(mask,3)`. The time series uses `audit(:,7)` and peaks at **130 active tracks** before the lifetime filter. The **4,277** retained tracks span at least five days. The argument `4` sets the minimum initial patch size in grid cells.

## Convert a footprint to geographic coordinates

```matlab
duration = arrayfun(@(t) numel(t.day),tracks);
[~,k] = max(duration);
t = tracks(k);
j = 1;
x = double(t.xloc{j}(:));
y = double(t.yloc{j}(:));
lon = g.lon_used(x);
lat = g.lat_used(y);
disp([t.day(j) numel(x)])
disp([lon(1) lat(1)])
```

The selected track starts on day 106 with nine cells. The first coordinate pair is 162.125°E, 47.125°S. Pair `xloc` and `yloc` element by element for each day. Each pair identifies one cell. The example keeps periodic longitude for consistency with the original regional benchmark. To isolate a new regional crop, use the [blank-column approach](14_pacific.md).

Run `example_3d()` to reproduce the figure and checks together. It repeats the full calculation. If `MHW_DATA_DIR` is set, the wrapper reads the files from that directory. The blocks above use the bundled files directly.

[Check daily ownership](06_audit.md) · [Recorded full-data results](../../validation/reports/real_metrics.txt)
