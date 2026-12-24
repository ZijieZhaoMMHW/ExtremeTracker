# 11 · Which ocean cells enter a coastal average?

[MATLAB index](README.md) · [Run the full script](code/walk_11_atlantic.m) · [Julia notebook](../../notebooks/11_atlantic_neighbors.ipynb)

Compare a 3° window and the 49 nearest wet centers in the western North Atlantic on 1 July 2015. Both methods start with the same binary heatwave mask.

Run the steps in order from the repository root. Each figure uses the arrays computed above it.

## 1. Set up the session

Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Read the coastal snapshot

Convert the presence mask to floating point. Exclude land by setting its values to NaN. Keep zero for ocean cells without a heatwave.

```matlab
f = load(fullfile(root,'data','cases','atlantic.mat'));
lon = f.lon; lat = f.lat;
wet = logical(f.wet); raw = double(f.raw); raw(~wet) = NaN;
disp(size(raw))
```

## 3. Calculate the two fractions

Use a 1.5° half-width and compare with the 49 nearest wet centers. The three-cell margin supplies neighbors to the coordinate window. Count changes only in the interior at an inclusive threshold of 0.5.

```matlab
window = grid_nearby_index(lon,lat,1.5);
box = convzz(raw,window,wet);
[near,neighbors] = knn_smooth(raw,lon,lat,wet,49);
assert(isequaln(near,convzz(raw,neighbors,wet)))
ix = 4:numel(lon)-3; iy = 4:numel(lat)-3;
assert(isequaln(box(ix,iy),f.window_reference(ix,iy)))
changed = (box>=0.5)~=(near>=0.5);
disp([nnz(wet(ix,iy)) nnz(changed(ix,iy))])
```

## 4. Map the interior

The black line follows the edge of the wet mask. Gray marks land. At a common scale, compare the two gradients along the coast.

```matlab
fields = {raw,box,near}; names = {'MHW mask','3° window','49 nearest neighbors'};
ax = style.axes(1,3,1240,405,true);
colormap(style.viridis);
for j = 1:3
    axes(ax(j)); z = fields{j}(ix,iy)';
    imagesc(lon(ix)-360,lat(iy),z,'AlphaData',isfinite(z)); axis xy; caxis([0 1]);
    set(gca,'Color',[.75 .75 .75]); hold on
    contour(lon(ix)-360,lat(iy),double(wet(ix,iy))',[.5 .5],'k','LineWidth',1.1);
    style.panel(gca,j,names{j},-70:5:-55,30:5:45,false,j>1);
end
style.scale(ax,'Active fraction');
style.save(gcf,'11_atlantic_fractions');
```

![Map the interior](figures/11_atlantic_fractions.png)

## 5. Inspect the largest change across the threshold

Of 1,831 wet centers, 18 change classification. Find the largest difference among them. The cross marks the target, orange marks active neighbors and blue marks inactive neighbors.

```matlab
[i,j] = find(changed(ix,iy));
ids = sub2ind(size(wet),i+3,j+3);
[~,k] = max(abs(near(ids)-box(ids)));
p = ids(k); [i,j] = ind2sub(size(wet),p);
ax = style.axes(1,2,1020,480); names = {'Window','Spherical KNN'};
colormap(style.viridis);
lists = {window{p},neighbors{p}};
for k = 1:2
    q = lists{k}; q = q(wet(q));
    [x,y] = ind2sub(size(wet),q);
    axes(ax(k)); scatter(lon(x)-360,lat(y),135,raw(q),'filled'); hold on
    colormap([30 119 146;208 93 47]/255); caxis([0 1]);
    plot(lon(i)-360,lat(j),'kx','LineWidth',2,'MarkerSize',15); grid on
    xlim(lon(i)-360+[-4.2 4.2]); ylim(lat(j)+[-3.5 3.5]);
    label = sprintf('%s (%d/%d active)',names{k},nnz(raw(q)),numel(q));
    style.panel(gca,k,label,-78:2:-70,38:2:44,false,k>1);
end
style.save(gcf,'11_neighbor_decision');
```

![Inspect the largest change across the threshold](figures/11_neighbor_decision.png)

## 6. Verify the neighbor lists

Check the stored ordering, both means and all changed classifications. Reuse a neighbor list for another day only when the grid and the wet mask stay fixed.

```matlab
ref = load(fullfile(root,'test','fixtures','case_atlantic.mat'));
assert(isequal(neighbors,ref.neighbors) && isequaln(box,ref.box))
assert(isequaln(near,ref.near) && isequal(changed,ref.changed))
```

## What to look for

At the selected center, the window contains 0 active cells out of 18. The spherical search extends farther across the available ocean and finds 25 out of 49. These neighbor lists are specific to the supplied crop.
