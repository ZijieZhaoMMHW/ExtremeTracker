# Follow one cell pair across an LLC90 seam

[MATLAB examples](README.md) · [Full MATLAB code](../example_4d_llc.m) · [Julia notebook](../../notebooks/04_llc_seams.ipynb)

A tile index locates storage. The seam table tells the tracker which horizontal cells on different tiles touch.

Run the blocks in order from the repository root.

## Decode the first pair

```matlab
setup_extremetracker
edges = load_seam_edges();
pair = edges(1,:);
[i,j,tile] = ind2sub([90 90 13],pair(:));
disp([i j tile])
tr = example_4d_llc();
ids = double(vertcat(tr.idx5{:}));
assert(numel(tr)==1 && numel(ids)==2)
```

![The first seam pair joins tile 1 at layer 1 on day 1 to tile 10 at layer 2 on day 2.](figures/04_llc.png)

Each row of the **6,910 × 2** table is an undirected horizontal contact. The two cells in the figure change layer and day by one. Both offsets are allowed across a seam.

## Remove only the cross-tile connection

```matlab
mask = false(90,90,13,2,3);
mask(ids) = true;
args = {'MinDuration',1,'Verbose',false};
two = track_mhw_4d_llc(mask,zeros(0,2),args{:});
one = track_mhw_4d_llc(mask,edges,args{:});
assert(numel(two)==2 && numel(one)==1)
assert(isequal(sort(double(vertcat(one.idx5{:}))),sort(ids)))
```

The horizontal table indexes `[i,j,tile]`. The daily `idx5` lists index the complete `[i,j,tile,depth,time]` array. Passing an empty table isolates every tile. Omitting that argument loads the bundled LLC90 contacts automatically.

[Compare edge and corner contacts](11_contacts.md) · [Inspect real native tracks](16_llc.md) · [Boundary validation](../../docs/validation_report.md)
