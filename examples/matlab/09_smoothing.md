# What does a fixed number of ocean neighbors mean near a pole?

[MATLAB examples](README.md) · [Full MATLAB code](../example_smoothing.m) · [Julia notebook](../../notebooks/09_knn_smoothing.ipynb)

Use a coarse grid with 30° longitude spacing and 15° latitude spacing. The northernmost row illustrates how longitude lines converge at high latitude.

Run the blocks in order from the repository root.

## Compare two means

```matlab
setup_extremetracker
[window,knn] = example_smoothing();
disp([window(1,end) knn(1,end)])
```

![Binary input, the rectangular window mean and the nine-neighbor mean on a coarse grid with missing land cells.](figures/09_smoothing.png)

The top-left center lies at 0°, 75°N. The rightmost column at 330°E lies just west of this center across the periodic boundary. The window gives **1.00** here and the nine-neighbor mean gives **0.67**. Gray cells are excluded. The rectangular window extends 30° in each direction and includes fewer latitude rows near the northern edge.

## See which centers enter KNN

```matlab
lon = 0:30:330;
lat = -75:15:75;
wet = true(12,11);
wet(3:5,4:7) = false;
data = zeros(12,11);
data([1 2 12],9:11) = 1;
data(~wet) = NaN;
[mean9,ids] = knn_smooth(data,lon,lat,wet,9);
[i,j] = ind2sub(size(wet),ids{1,end});
disp([lon(i)' lat(j)'])
assert(isequaln(mean9,knn) && isequaln(mean9,convzz(data,ids,wet)))
```

KNN includes the target center. Missing values are omitted after choosing the nearest wet centers. You can reuse `ids` with `convzz` on another day if the grid and wet mask stay fixed. Choose the averaging rule before thresholding the fractions and running a tracker.

[Inspect a real coastal threshold change](13_atlantic.md) · [KNN function](../../functions/knn_smooth/README.md)
