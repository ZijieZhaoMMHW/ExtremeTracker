# What happens when a surface patch splits or merges?

[MATLAB examples](README.md) · [Full MATLAB code](../example_overlap.m) · [Julia notebook](../../notebooks/01_tracking_concepts.ipynb)

Follow three small masks across eight days. Each row changes one feature, so the colors are easy to trace.

Run the blocks in order from the repository root.

## Follow the colors from day 4 to day 5

```matlab
setup_extremetracker
c = example_overlap();
disp([numel(c.periodic) numel(c.split) numel(c.merge)])
disp(c.split.split_day(:)')
```

![Three sequences show periodic edges, a split with one identity and a merger with two identities.](figures/01_overlap.png)

The counts are **1, 1 and 2**. Across the top row the first and last longitude columns touch. The middle patch separates on day 5. The tracker keeps both branches in the same history and records split days 5 through 8. In the last row, the two existing tracks divide the merged patch between them. The middle and last rows can therefore show the same shape with different identities.

## Build the split yourself

```matlab
mask = false(12,7,8);
mask(3:7,3,1:4) = true;
mask([3 4 6 7],3,5:8) = true;
[tr,audit] = mhwtrack(mask,(0:30:330)',(-3:3)',1);
assert(isequaln(tr,c.split))
assert(all(audit(:,1)==audit(:,2)) && ~any(any(audit(:,3:6))))
disp(cellfun(@numel,tr.xloc)')
```

Each of the two new patches overlaps its predecessor completely when measured relative to the smaller patch. The link threshold is 0.5. The last argument `1` keeps one-cell daily patches. A separate five-day rule filters short tracks.

[Trace these identities in the Pacific](14_pacific.md) · [Function details](../../functions/track_mhw_3d/README.md)
