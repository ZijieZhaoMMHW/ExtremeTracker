# Which LLC90 cells touch only at a corner?

[MATLAB examples](README.md) · [Full MATLAB code](../example_contacts.m) · [Julia notebook](../../notebooks/11_corner_contacts.ipynb)

Two cells on different tiles can share a vertex without sharing an edge. Switching between two seam tables shows exactly when that distinction changes the number of events.

Run the blocks in order from the repository root.

## Compare the two sets of pairs

```matlab
setup_extremetracker
a = example_contacts();
edges = load_seam_edges([],'sharedEdges');
corners = load_seam_edges([],'cornerEdges');
allPairs = load_seam_edges();
disp([size(edges,1) size(corners,1) size(allPairs,1)])
assert(isequal(sortrows(sort([edges;corners],2)),sortrows(sort(allPairs,2))))
```

![Counts for each pair of tiles, split into shared edges and vertex-only contacts on a common scale.](figures/11_contacts.png)

The **2,314** edge pairs and **4,596** vertex-only pairs together make up the full **6,910** contacts. Each off-diagonal entry has a mirror image. Sum just the upper triangle to count each pair once.

## Inspect one diagonal step

```matlab
[i,j,tile] = ind2sub([90 90 13],a.pair(:));
disp([i j tile])
disp([numel(a.edgeOnly) numel(a.full)])
assert(sum(sum(triu(a.counts(:,:,2),1)))==size(corners,1))
assert(numel(a.edgeOnly)==2 && numel(a.full)==1)
```

The pair connects `[1 1 1]` to `[90 25 10]` in `[i j tile]` order. The example places the first cell on layer 1 of day 1 and the second on layer 2 of day 2. It sets `MinDuration` to one so a single cell can survive the filter. With only shared edges, two events remain. Adding the vertex contact joins the two cells into one event.

[Decode a seam pair](04_llc.md) · [Inspect a real tile crossing](16_llc.md) · [Seam tables](../../functions/load_seam_edges/README.md)
