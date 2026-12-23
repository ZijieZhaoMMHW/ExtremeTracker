# How do 19 tracks fit inside six connected events?

[MATLAB examples](README.md) · [Full MATLAB code](../example_pacific.m) · [Julia notebook](../../notebooks/14_pacific_tracks.ipynb)

The eastern tropical Pacific mask covers 1 May to 30 June 1997. Two trackers retain the same grid cells on the same days. Why do their counts differ?

Run the blocks in order from the repository root.

## Track the same 61 days twice

```matlab
setup_extremetracker
p = example_pacific();
disp([numel(p.overlap) numel(p.axial) numel(p.direct)])
```

The output is `19  6  6`. The first count comes from daily overlap (`mhwtrack`). The next two use six and 26 neighbors in longitude, latitude and time. All three runs require five occupied days.

![Daily overlap and direct connectivity on 1 May, 9 June and 30 June. Several patches in the top row belong to a single teal component below.](figures/14_pacific.png)

Read across each row to follow one definition. Compare the green, orange and purple areas on 9 June. Daily overlap can preserve distinct histories when patches merge. A connected path can link those areas into a single event. Colors identify tracks **within each row**.

## Check the footprint before comparing IDs

```matlab
s = load(fullfile('data','cases','pacific.mat'));
assert(isequal(p.byDay>0,p.byPath>0))
disp([nnz(s.mask) nnz(p.byDay) nnz(s.mask)-nnz(p.byDay)])
parents = zeros(numel(p.overlap),1);
for k = 1:numel(parents)
    owner = unique(p.byPath(p.byDay==k));
    assert(isscalar(owner) && owner>0)
    parents(k) = owner;
end
disp(accumarray(parents,1)')
```

Both methods retain **199,070 of 199,131 cell-days**. The last line prints `13  1  2  1  1  1`. One connected event contains 13 overlap tracks, another contains two, and the remaining four contain one each. This check compares all occupied positions through time, even when local track numbers differ.

## Apply the same calls to a regional crop

```matlab
mask = false(size(s.mask,1)+2,size(s.mask,2),size(s.mask,3));
mask(2:end-1,:,:) = s.mask;
lon = [s.lon(1)-0.5 s.lon s.lon(end)+0.5];
[tracks,audit] = mhwtrack(mask,lon,s.lat,1);
paths = track_mhw_3d_connected(mask,'Connectivity',26);
assert(isequaln(tracks,p.overlap) && isequaln(paths,p.direct))
```

The half-degree crop spans 135°W to 75°W. A blank column at each end prevents false links between these edges under periodic longitude. Subtract one from a padded longitude index to recover the original column. Keep the ends connected on a complete global grid.

[Inspect the 61 removed cell-days](06_audit.md) · [Try a diagonal path](08_motion.md) · [Data source](../../data/cases/README.md)
