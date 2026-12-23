# Can a four-dimensional event cross every axis at once?

[MATLAB examples](README.md) · [Full MATLAB code](../example_4d_lonlat.m) · [Julia notebook](../../notebooks/03_regular_4d.ipynb)

Two active cells sit at opposite longitude edges of an eight-column grid. Latitude, depth and time each advance by one step.

Run the blocks in order from the repository root.

## Test the periodic diagonal

```matlab
setup_extremetracker
tr = example_4d_lonlat();
ids = double(vertcat(tr.idx4{:}));
[i,j,z,t] = ind2sub([8 6 3 7],ids);
disp([i j z t])
assert(numel(tr)==1 && isequal(double(tr.day(:)),[1;2]))
```

![Longitude indices one and eight on adjacent latitudes, layers and dates. Color indicates the local day.](figures/03_lonlat.png)

The rows are `[1 3 1 1]` and `[8 4 2 2]`. In an 80-neighbor search all four coordinates may change by one simultaneously. Longitude 8 touches longitude 1 across the seam.

## Move the second point down one more layer

```matlab
mask = false(8,6,3,7);
mask(1,3,1,1) = true;
mask(8,4,3,2) = true;
apart = track_mhw_4d_lonlat(mask,'MinDuration',1,'Verbose',false);
assert(numel(apart)==2)
```

The depth gap is now two. Depth and time have bounded edges. The one-day minimum here and in the plotted example ensures that the filter keeps both isolated cells.

[Repeat the test with three Southern Ocean events](15_dateline.md) · [Regular-grid options](../../functions/track_mhw_4d_lonlat/README.md)
