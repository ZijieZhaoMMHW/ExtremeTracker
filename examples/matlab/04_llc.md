# 04 · How do events cross LLC90 tile boundaries?

[MATLAB index](README.md) · [Run the full script](code/walk_04_llc.m) · [Julia notebook](../../notebooks/04_llc_seams.ipynb)

Locate the 13 tiles on the actual ECCO grid, inspect the orientation of a seam and test four ways for cells to meet in depth and time. The geometry is real. The two-cell events are constructed controls.

Run the steps in order from the repository root. Each figure uses the arrays computed above it.

## 1. Set up the session

Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Read the native coordinates and seam table

Use one-based horizontal indices in i, j, tile order. Each row connects cells that share a physical vertex. Tile numbers alone do not imply adjacency.

```matlab
gridData = load(fullfile(root,'test','fixtures','llc90_topology.mat'));
XC = double(gridData.XC); YC = double(gridData.YC);
edges = load_seam_edges();
assert(isequal(size(edges),[6910 2]))
tile = ceil(edges/8100);
disp(size(edges))
```

## 3. Locate the tiles and count their contacts

Plot every twelfth cell center on the left. The right panel counts contacts symmetrically. Each physical pair appears twice in the matrix.

```matlab
h = accumarray(tile,1,[13 13]); counts = h+h';
ax = style.axes(1,2,1280,560,true,100);
colormap(style.viridis);
axes(ax(1)); ids = 1:12:numel(XC);
scatter(XC(ids),YC(ids),9,ceil(ids/8100),'filled');
colormap(ax(1),style.colors(1:13,:)); caxis([.5 13.5]); axis([-180 180 -90 90]);
b = colorbar('southoutside'); b.Ticks = 1:13; b.Label.String = 'Tile ID';
style.panel(gca,1,'LLC90 grid',-120:60:120,-60:30:60);
axes(ax(2)); imagesc(counts'); axis xy; xticks(1:2:13); yticks(1:2:13);
xlabel('Tile B'); ylabel('Tile A'); style.panel(gca,2,'Seam pairs');
style.scale(ax(2),'Pair count');
style.save(gcf,'04_llc_geography_and_topology');
```

![Locate the tiles and count their contacts](figures/04_llc_geography_and_topology.png)

## 4. Inspect the orientation of one seam

Choose the tile pair with the most contacts. Match each endpoint by row in the table, preserving the original order. Tiles 4 and 1 form the selected pair. Red diamonds mark the first contact. A rotated edge needs no manual reversal.

```matlab
[~,loc] = max(counts(:)); [ta,tb] = ind2sub([13 13],loc);
rows = find((tile(:,1)==ta & tile(:,2)==tb) | (tile(:,1)==tb & tile(:,2)==ta));
ends = edges(rows,:); flipRows = tile(rows,1)~=ta;
ends(flipRows,:) = ends(flipRows,[2 1]);
tiles = [ta tb]; ax = style.axes(1,2,990,505,true);
colormap(style.viridis);
for k = 1:2
    [ii,jj] = ind2sub([90 90],mod(ends(:,k)-1,8100)+1);
    axes(ax(k)); scatter(ii,jj,34,1:numel(rows),'filled'); hold on
    scatter(ii(1),jj(1),125,[.86 .08 .24],'d','filled');
    axis([-2 93 -2 93]); xlabel('i index');
    if k==1, ylabel('j index'); else, yticklabels({}); end
    style.panel(gca,k,sprintf('Tile %d',tiles(k)));
end
style.scale(ax,'Pair order');
style.save(gcf,'04_llc_orientation');
```

![Inspect the orientation of one seam](figures/04_llc_orientation.png)

## 5. Track four depth and time offsets

Place two cells on the first selected pair. Blue points share one event. Orange indicates a second event. Two-step gaps in either depth or time break the link.

```matlab
pair = edges(rows(1),:); nh = 90*90*13;
cases = [1 1 1 1;1 2 1 2;1 3 1 1;1 1 1 3];
names = {'Same day, layer','Diagonal','Depth gap','Time gap'};
expected = [1 1 2 2]; colors = [.25 .41 .88;1 .55 0];
ax = style.axes(1,4,1220,365);
for k = 1:4
    z = cases(k,1:2); d = cases(k,3:4);
    ids = pair + nh*(z-1+3*(d-1));
    mask = false(90,90,13,3,3); mask(ids) = true;
    tr = track_mhw_4d_llc(mask,edges,'MinDuration',1,'Verbose',false);
    assert(numel(tr)==expected(k))
    parts = arrayfun(@(t) vertcat(t.idx5{:}),tr,'UniformOutput',false);
    assert(isequal(sort(double(vertcat(parts{:}))),sort(ids(:))))
    axes(ax(k)); scatter(d,z,185,colors([1 numel(tr)],:),'filled');
    axis([.5 3.5 .5 3.75]); xticks(1:3); yticks(1:3);
    if k==1
        text(1,1.36,'A + B','HorizontalAlignment','center','FontSize',15);
    else
        text(d,z+.36,{'A','B'},'HorizontalAlignment','center','FontSize',15);
    end
    xlabel('Local day'); if k==1, ylabel('Depth index'); else, yticklabels({}); end
    style.panel(gca,k,names{k});
end
style.save(gcf,'04_llc_seam_cases');
```

![Track four depth and time offsets](figures/04_llc_seam_cases.png)

## 6. Test all 6,910 seam pairs

The supplied batches separate unrelated contacts. Check the nine combinations of one-step offsets and four two-step controls. Verify the component sizes and members for all 89,830 pair cases. This check runs without rewriting the reference data.

```matlab
f = load(fullfile(root,'test','fixtures','boundaries.mat'));
for k = 1:size(f.offsets,1)
    dz = f.offsets(k,1); dt = f.offsets(k,2);
    join = max(abs([dz dt]))<=1;
    for b = 1:max(f.batches)
        p = edges(f.batches==b,:);
        a = p(:,1)+nh*(max(0,-dz)+3*max(0,-dt));
        c = p(:,2)+nh*(max(0,dz)+3*max(0,dt));
        mask = false(90,90,13,3,3); mask([a;c]) = true;
        tr = track_mhw_4d_llc(mask,edges,'MinDuration',1,'Verbose',false);
        assert(numel(tr)==f.llc_count(k,b))
        parts = arrayfun(@(t) sort(double(vertcat(t.idx5{:})))',tr,'UniformOutput',false);
        if join, expected = sort([a c],2); else, expected = [a;c]; end
        assert(isequal(sortrows(vertcat(parts{:})),sortrows(expected)))
    end
end
disp(size(f.offsets,1)*size(edges,1))
```

## 7. Check the small reference grids

For five additional masks, load the matching two-tile topology. Compare the complete daily indices and counts for every track.

```matlab
f = load(fullfile(root,'test','fixtures','llc4d.mat'));
for k = 1:numel(f.masks)
    tr = track_mhw_4d_llc(f.masks{k},f.seamEdges,'MinDuration',1,'Verbose',false);
    assert(isequaln(tr,f.tracks{k}))
end
```

## What to look for

The four panels give 1, 1, 2 and 2 events. A location on another tile is reachable only through a supplied contact. Example 09 isolates corner contacts and example 14 follows an observed crossing.
