# What does the event boundary change on a moving disk?

[MATLAB examples](README.md) · [Full MATLAB code](../example_normalization.m) · [Julia notebook](../../notebooks/05_auxiliary_spn.ipynb)

Try spatial and temporal normalization on three short surface tracks from the bundled 731-day field. The input values have no confirmed physical units, so the color scale shows field values.

Run the blocks in order from the repository root.

## Compare both boundary rules

```matlab
setup_extremetracker
a = example_normalization();
disp(a.radius(:)')
disp(size(a.event))
assert(isequal(size(a.event),[100 100 5 3]))
```

![Event-only and full-field disks at the beginning, midpoint and end of the first surface track.](figures/05_normalization.png)

The radii are about **103.02, 138.90 and 287.40 km**. The panels show the first track. Blue in the upper row includes zeros imposed outside the daily boundary. Gray inside the disk marks unavailable samples. The lower row keeps surrounding field values where interpolation is possible. A zero imposed by the boundary has a different meaning from a missing observation.

## Inspect the normalized coordinates

```matlab
s = load(fullfile('test','fixtures','spn_real_0.mat'));
[r,daily,stages,x,y] = spn(s.tr,s.lon,s.lat,s.anomaly,0,1,100,'none');
assert(isequaln(stages,a.event))
assert(isequaln(stages(:,:,1,1),daily{1}(:,:,1)))
disp([min(x(:)) max(x(:)) min(y(:)) max(y(:))])
```

The first two axes are radius and angle. Use `x` and `y` for plotting the disk. The last two axes of `stages` are normalized time and track number. The first track spans six days, so the midpoint lies halfway between days 3 and 4. The example checks each track against stored reference fields, including the locations of zeros and NaNs.

## Check a local average on a fixed grid

Use a second, smaller field to see how a 2° half-width reaches across 0° longitude. The SPN calls above use the original field.

```matlab
f = load(fullfile('test','fixtures','auxiliary.mat'));
near = grid_nearby_index(f.lon_aux,f.lat_aux,f.res);
smoothed = convzz(f.data,near,f.ocean);
assert(isequal(near,f.near) && isequaln(smoothed,f.smooth))
disp(f.data(near{1,2})')
disp(smoothed(1,2))
```

At 0° longitude and 0° latitude, the window contains six values. One is missing. The remaining five values, including the center, have a mean of **7**. The ocean mask selects the centers to evaluate. Set missing neighbors to `NaN` before calling `convzz` to exclude them from the mean. [Compare a coordinate window and spherical KNN](09_smoothing.md).

[Normalize a 230-day SST anomaly](07_tasman.md) · [Change the source buffer](12_buffer.md) · [SPN parameters](../../functions/spn/README.md)
