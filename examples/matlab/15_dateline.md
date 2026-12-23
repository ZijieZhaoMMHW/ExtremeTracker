# Does moving the longitude seam change a track?

[MATLAB examples](README.md) · [Full MATLAB code](../example_volume.m) · [Julia notebook](../../notebooks/15_dateline_tracks.ipynb)

Recover three selected Southern Ocean events from a single binary volume. The ECCOv4r4 window runs from 17 July to 4 August 1995 and keeps all 720 longitude columns.

Run the blocks in order from the repository root.

## Find the fragments

```matlab
setup_extremetracker
v = example_volume('dateline');
disp([v.info.n_components_before_periodic_union numel(v.tracks)])
disp(arrayfun(@(t) sum(t.nvoxels),v.tracks))
```

![Southern Ocean event locations on either side of 180 degrees and occupied layer depths over 19 days.](figures/15_dateline.png)

Five components on the grid with closed edges become **three events** after joining the longitude edges. The largest contains 8,804 occupied space–time cells. The dashed line marks 180°. The map displays longitudes continuously across that line. The second panel uses positive layer-center depths in meters. A single map point can represent multiple layers and days.

## Move the seam and compare every occupied index

```matlab
s = load(fullfile('data','cases','dateline.mat'));
dims = double(s.dims);
mask = false(dims);
mask(s.indices) = true;
shift = dims(1)/2;
[moved,info] = track_mhw_4d_lonlat(circshift(mask,shift,1),'Verbose',false);
assert(info.n_components_before_periodic_union==3 && numel(moved)==3)
for k = 1:numel(moved)
    ids = double(vertcat(moved(k).idx4{:}));
    [x,y,z,t] = ind2sub(dims,ids);
    x = mod(x-1-shift,dims(1))+1;
    original = sub2ind(dims,x,y,z,t);
    [found,loc] = ismember(original,double(s.indices(:)));
    assert(all(found))
    group = unique(v.predicted(loc));
    assert(isscalar(group))
    expected = double(s.indices(v.predicted==group));
    assert(isequal(sort(original(:)),sort(expected(:))))
end
```

After the half-turn, the search already finds three groups before joining the grid edges. Undoing the shift gives the original membership of all **9,937** occupied cells. Comparing counts alone could miss a cell that moved to a different group.

The file stores complete selected tracks. Its `member` labels are reserved for checking the result. The input omits unrelated events, so these counts apply only to this exercise.

[Regular-grid two-cell test](03_lonlat.md) · [Data layout and provenance](../../data/cases/README.md)
