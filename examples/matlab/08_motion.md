# Can one moving cell form a six-day event?

[MATLAB examples](README.md) · [Full MATLAB code](../example_connected.m) · [Julia notebook](../../notebooks/08_direct_motion.ipynb)

A single cell moves east each day and alternates between two latitude rows. It crosses from 330°E to 0° on day 3.

Run the blocks in order from the repository root.

## Read the ordered path

```matlab
setup_extremetracker
tr = example_connected();
ids = double(vertcat(tr.idx3{:}));
[x,y,t] = ind2sub([12 7 6],ids);
disp([t x y])
assert(isequal(x(:)',[11 12 1 2 3 4]))
```

![Six cells colored by day along a path that crosses the first and last longitude columns.](figures/08_motion.png)

Day 2 is at column 12. Day 3 is at column 1. They touch across the periodic edge through a diagonal in space and time.

## Change the connectivity

```matlab
mask = false(12,7,6);
mask(ids) = true;
six = track_mhw_3d_connected(mask,'Connectivity',6,'MinDuration',1);
full = track_mhw_3d_connected(mask,'Connectivity',26,'MinDuration',1);
overlap = mhwtrack(mask,0:30:330,-3:3,1);
disp([numel(six) numel(full) numel(overlap)])
cc = bwconncomp_periodic_lon(mask,26);
assert(cc.NumObjects==1 && numel(six)==6 && isempty(overlap))
```

Six-neighbor connectivity gives six isolated cells. With 26 neighbors the same cells form one path. The overlap method finds no shared daily area and its five-day filter discards all six short tracks. The low-level `cc.PixelIdxList` stores component indices before any duration filter.

[Compare methods on real data](14_pacific.md) · [Connectivity options](../../functions/track_mhw_3d_connected/README.md)
