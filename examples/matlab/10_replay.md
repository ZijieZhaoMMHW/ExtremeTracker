# Can the tracker reconstruct an archived event?

[MATLAB examples](README.md) · [Full MATLAB code](../example_replay.m) · [Julia notebook](../../notebooks/10_archived_events.ipynb)

Replay one event on a regular grid and one on LLC90. Each input contains just the occupied cells of one archived event. The test checks how the tracker groups them and preserves their indices.

Run the blocks in order from the repository root.

## Rebuild a regular-grid mask

```matlab
setup_extremetracker
regular = example_replay('lonlat');
assert(numel(regular.day)==6 && sum(regular.nvoxels)==210)
disp([double(regular.day(:)) double(regular.nvoxels(:))])
```

![Horizontal cells in regular-grid event 1154 by archive day and depth index.](figures/10_lonlat.png)

Event **1154** spans six days and four layers on a 720 × 360 grid. Read down a column and add the counts to get that day’s `nvoxels`. The daily totals are 36, 40, 40, 40, 40 and 14. The archive starts this excerpt at day 33 and depth index 40. The replay numbers both from one.

## Restore the archive coordinates on LLC90

```matlab
llc = example_replay('llc');
assert(numel(llc.day)==12 && sum(llc.nvoxels)==429)
s = load(fullfile('test','fixtures','event_llc.mat'));
ids = double(vertcat(llc.idx5{:}));
assert(isequal(sort(ids(:)),sort(double(s.indices(:)))))
[i,j,tile,z,t] = ind2sub(double(s.dims),ids);
day = double(s.first_day)+t-1;
layer = double(s.first_depth)+z-1;
disp([min(day) max(day) min(layer) max(layer)])
assert(isequal(accumarray(t(:),1),double(llc.nvoxels(:))))
```

![Horizontal cells in native LLC90 event 18 by archive day and depth index.](figures/10_llc.png)

Event **18** spans archive days 1–12 and layers 6–8. The colors count occupied horizontal cells in a layer on one day. The two grids have different cell areas and independent color scales.

These excerpts start from known event footprints. They can test a boundary join, but cannot show whether nearby events would also have joined in the full archive.

[Move the longitude seam](15_dateline.md) · [Replay multiple LLC events](16_llc.md)
