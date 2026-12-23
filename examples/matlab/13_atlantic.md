# Which ocean cells enter a coastal average?

[MATLAB examples](README.md) · [Full MATLAB code](../example_atlantic.m) · [Julia notebook](../../notebooks/13_atlantic_neighbors.ipynb)

In this western North Atlantic snapshot from 1 July 2015, a 3° window can contain far fewer than 49 wet cells. Compare it with the nearest 49 wet centers on the sphere.

Run the blocks in order from the repository root.

## Reproduce the two fractions

```matlab
setup_extremetracker
a = example_atlantic();
s = load(fullfile('data','cases','atlantic.mat'));
ix = 4:numel(s.lon)-3;
iy = 4:numel(s.lat)-3;
assert(isequaln(a.box(ix,iy),s.window_reference(ix,iy)))
disp([nnz(s.wet(ix,iy)) nnz(a.changed(ix,iy))])
```

![Binary presence, a three-degree mean and a 49-neighbor mean near the western North Atlantic coast.](figures/13_atlantic.png)

Gray cells have no usable ocean value. A wet cell without a heatwave contributes zero. The outer three rows and columns supply neighbors for the 3° window, so the comparison uses the interior only. Of **1,831 wet centers**, 18 change classification at the inclusive 0.5 threshold.

## Inspect one decision

```matlab
window = grid_nearby_index(s.lon,s.lat,1.5);
p = sub2ind(size(s.wet),9,28);
boxIDs = window{p};
boxIDs = boxIDs(logical(s.wet(boxIDs)));
nearIDs = a.neighbors{p};
disp([nnz(s.raw(boxIDs)) numel(boxIDs); nnz(s.raw(nearIDs)) numel(nearIDs)])
assert(a.box(p)==0 && abs(a.near(p)-25/49)<1e-12)
```

At this center the rectangular window has **0 active cells out of 18**. KNN reaches further across the available ocean and finds **25 out of 49**. The two choices change which cells contribute to the mean. KNN here searches only the supplied crop.

[Try the high-latitude example](09_smoothing.md) · [Data source](../../data/cases/README.md)
