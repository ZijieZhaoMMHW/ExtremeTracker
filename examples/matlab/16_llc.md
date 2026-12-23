# Which native LLC tiles share a subsurface event?

[MATLAB examples](README.md) · [Full MATLAB code](../example_volume.m) · [Julia notebook](../../notebooks/16_llc_tracks.ipynb)

The March 1995 North Atlantic example retains the 90 × 90 × 13 horizontal grid, eight layers and 25 days. It mixes four selected ECCOv4r4 events before tracking.

Run the blocks in order from the repository root.

## Recover the events

```matlab
setup_extremetracker
v = example_volume('llc');
disp([v.info.n_tile_components numel(v.tracks) numel(v.predicted)])
```

![Four recovered events at native North Atlantic cell centers and their layer-center depths during March 1995.](figures/16_llc.png)

The output is `5  4  3057`. Five tile-local components become four events. Each color denotes the same event in both panels. Positions on the left are native cell centers. No interpolation is involved.

## Withhold the seam table

```matlab
s = load(fullfile('data','cases','llc.mat'));
dims = double(s.dims);
mask = false(dims);
mask(s.indices) = true;
pieces = track_mhw_4d_llc(mask,zeros(0,2),'MinDuration',1,'Verbose',false);
assert(numel(pieces)==5)
assert(sum(arrayfun(@(t) sum(t.nvoxels),pieces))==nnz(mask))
```

Setting the duration threshold to one day keeps even short pieces visible. With an empty pair table every tile is isolated. The default call in the example uses [the supplied LLC90 pairs](../../data/llc_grid).

## Identify the two sides

```matlab
[~,~,tile,layer,day] = ind2sub(dims,double(s.indices(:)));
counts = accumarray([v.predicted tile],1,[numel(v.tracks) 13]);
k = find(sum(counts>0,2)>1);
assert(isscalar(k))
disp(find(counts(k,:)))
disp(counts(k,[3 11]))
assert(isequal(counts(k,[3 11]),[2777 30]))
```

Of the 2,807 occupied cells in the crossing event, only 30 lie on tile 11. Those cells can be hard to distinguish in a horizontal projection. The `layer` and `day` vectors let you restrict the comparison to a single slice. The example checks every occupied index against the saved groups after tracking.

[Inspect a single seam pair](04_llc.md) · [Compare edges and corners](11_contacts.md) · [Data source](../../data/cases/README.md)
