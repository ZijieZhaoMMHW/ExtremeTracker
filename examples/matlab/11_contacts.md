# 11 · Which LLC90 cells touch only at a corner?

[MATLAB index](README.md) · [Run the full script](code/walk_11_contacts.m) · [Julia notebook](../../notebooks/11_corner_contacts.ipynb)

Two cells on different tiles can share a vertex without sharing an edge. Change only the seam table to see when this affects the event count.

Run the steps in order from the repository root. Each figure uses the arrays computed above it.

## 1. Set up the session

Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Load the three seam tables

Each undirected row contains two horizontal indices. The 2,314 shared edges and 4,596 vertex-only pairs form the full set of 6,910 contacts.

```matlab
shared = load_seam_edges([],'sharedEdges');
corners = load_seam_edges([],'cornerEdges');
pairs = load_seam_edges();
assert(isequal(sortrows(sort([shared;corners],2)),sortrows(sort(pairs,2))))
disp([size(shared,1) size(corners,1) size(pairs,1)])
```

## 3. Track one diagonal step

Place the first corner pair on layers 1 and 2 of consecutive days. A minimum duration of one keeps both isolated cells visible. Compare the tracks with and without the vertex contacts.

```matlab
pair = corners(1,:);
[i,j,tile] = ind2sub([90 90 13],pair(:)); disp([i j tile])
mask = false(90,90,13,2,2);
mask([pair(1) pair(2)+3*90*90*13]) = true;
args = {'MinDuration',1,'Verbose',false};
apart = track_mhw_4d_llc(mask,shared,args{:});
joined = track_mhw_4d_llc(mask,pairs,args{:});
assert(numel(apart)==2 && numel(joined)==1)
assert(isequal(sort(double(vertcat(joined.idx5{:}))),find(mask)))
```

## 4. Count contacts for each tile pair

Plot the two types of contact on the same scale. Each pair appears on both sides of the diagonal. Sum the upper triangle to count each pair once.

```matlab
ax = style.axes(1,2,1070,545,true);
colormap(style.viridis);
names = {'Shared edge','Vertex only'}; tables = {shared,corners};
for k = 1:2
    tiles = ceil(tables{k}/8100);
    h = accumarray(tiles,1,[13 13]); counts = h+h';
    assert(sum(sum(triu(counts,1)))==size(tables{k},1))
    axes(ax(k)); imagesc(counts); axis xy; caxis([0 320]);
    xlabel('Tile'); xticks(1:13); yticks(1:13);
    if k==1, ylabel('Tile'); else, yticklabels({}); end
    style.panel(gca,k,names{k});
end
style.scale(ax,'Pairs');
style.save(gcf,'11_corner_contacts');
```

![Count contacts for each tile pair](figures/11_corner_contacts.png)

## What to look for

The first corner contact connects [1, 1, 1] to [90, 25, 10] in i, j, tile order. This single contact turns two events into one.
