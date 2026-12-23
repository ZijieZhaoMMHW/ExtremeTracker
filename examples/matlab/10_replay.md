# 10 · Can the tracker reconstruct two archived events?

[MATLAB index](README.md) · [Run the full script](code/walk_10_replay.m) · [Julia notebook](../../notebooks/10_archived_events.ipynb)

Replay one regular-grid event and one native LLC90 event. Each input contains the occupied cells of a single known event. This checks grouping and indexing within those excerpts.

Run the steps in order from the repository root. Each figure uses the arrays computed above it.

## 1. Set up the session

Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Read the occupied indices

The original horizontal dimensions are preserved. Only the time and depth origins shift. Build a logical mask for each excerpt from its one-based, column-major indices.

```matlab
a = load(fullfile(root,'test','fixtures','event_lonlat.mat'));
b = load(fullfile(root,'test','fixtures','event_llc.mat'));
regular = false(double(a.dims)); regular(a.indices) = true;
llc = false(double(b.dims)); llc(b.indices) = true;
disp(size(regular)); disp(size(llc))
```

## 3. Join the fragments and check membership

Each bounded search initially finds multiple fragments. Longitude wrapping recovers all 210 cells of event 1154 over six days. The LLC seams recover all 429 cells of event 18 over twelve days.

```matlab
[tr,info] = track_mhw_4d_lonlat(regular,'Verbose',false);
[tc,meta] = track_mhw_4d_llc(llc,load_seam_edges(),'Verbose',false);
assert(info.n_components_before_periodic_union>1 && meta.n_tile_components>1)
assert(numel(tr)==1 && numel(tc)==1)
assert(isequal(sort(double(vertcat(tr.idx4{:}))),find(regular)))
assert(isequal(sort(double(vertcat(tc.idx5{:}))),find(llc)))
disp([sum(tr.nvoxels) sum(tc.nvoxels)])
```

## 4. Restore archive dates and layer numbers

Sum each column to recover the daily voxel count. Color denotes occupied horizontal cells at a given layer and time. Grid cells differ in area and the two panels use independent scales.

```matlab
ax = style.axes(1,2,1200,410,true,205);
colormap(style.viridis);
files = {a,b}; tracks = {tr,tc}; occupied = {tr.idx4,tc.idx5};
names = {'Regular grid, event 1154','LLC90, event 18'};
for k = 1:2
    f = files{k}; dims = double(f.dims); nz = dims(end-1); nt = dims(end);
    ids = double(vertcat(occupied{k}{:}));
    [~,z,t] = ind2sub([prod(dims(1:end-2)) nz nt],ids);
    counts = accumarray([z t],1,[nz nt]);
    assert(isequal(sum(counts,1)',double(tracks{k}.nvoxels(:))))
    days = double(f.first_day)+(0:nt-1);
    layers = double(f.first_depth)+(0:nz-1);
    axes(ax(k)); imagesc(days,layers,counts); yticks(layers);
    xlabel('Archive day'); ylabel('Depth index');
    style.scale(ax(k),'Cells'); style.panel(gca,k,names{k});
end
style.save(gcf,'10_archived_depth_time');
```

![Restore archive dates and layer numbers](figures/10_archived_depth_time.png)

## What to look for

The regular record begins on archive day 33 at layer 40. Its daily totals are 36, 40, 40, 40, 40 and 14. The LLC record covers days 1–12 and layers 6–8. Other events were excluded from both masks.
