# How much of the sampling disk has data?

[MATLAB examples](README.md) · [Full MATLAB code](../example_buffer.m) · [Julia notebook](../../notebooks/12_spn_dateline.ipynb)

A three-day synthetic event crosses 0° longitude from 358°E to 1°E. Compare the same sampling disk with two different search distances for the source data.

Run the blocks in order from the repository root.

## Hold the radius fixed

```matlab
setup_extremetracker
a = example_buffer();
disp([a.radius 1.2*a.radius])
disp([nnz(isfinite(a.plain)) nnz(isfinite(a.buffered))])
```

![Normalized fields at the start, midpoint and end with zero and 225 km of extra source data.](figures/12_buffer.png)

The event radius is **208.14 km**. Multiplying by 1.2 gives a sampling radius of **249.77 km** in both rows. The lower row uses an extra 225 km of source data for interpolation. Color shows the unitless field. Gray inside the circle marks missing samples.

## Reproduce the second row with `spn`

```matlab
f = load(fullfile('test','fixtures','spn_options.mat'));
[r,daily,z,x,y] = spn(f.tr,f.lon,f.lat,f.data,1,1.2,27,'none',225);
assert(isequaln(z,a.buffered) && isequal(r,a.radius))
assert(isequaln(z(:,:,1),daily{1}(:,:,1)))
assert(isequaln(z(:,:,5),daily{1}(:,:,end)))
disp(nnz(isfinite(z) & ~isfinite(a.plain)))
```

The finite sample count rises from **2,503 to 3,237** across the five stages. The last line identifies 734 samples that gain interpolation support. The figure shows stages 1, 3 and 5. The option `'none'` disables spatial extrapolation. Where interpolation still lacks support, the array keeps `NaN`.

[Change the boundary mask](05_normalization.md) · [Try Tasman Sea anomalies](07_tasman.md) · [SPN options](../../functions/spn/README.md)
