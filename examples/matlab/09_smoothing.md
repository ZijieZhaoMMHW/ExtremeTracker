# 09 · Which neighbors count at high latitudes?

[MATLAB index](README.md) · [Run the full script](code/walk_09_smoothing.m) · [Julia notebook](../../notebooks/09_knn_smoothing.ipynb)

As longitude lines converge, a fixed angular window and a fixed number of wet centers can cover different regions. Compare both at 0°, 75°N.

Run the steps in order from the repository root. Each figure uses the arrays computed above it.

## 1. Set up the session

Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Create the grid and mask land

The grid spacing is 30° in longitude and 15° in latitude. Exclude missing cells before averaging.

```matlab
lon = 0:30:330; lat = -75:15:75;
ocean = true(12,11); ocean(3:5,4:7) = false;
data = zeros(12,11); data([1 2 12],9:11) = 1;
data(~ocean) = NaN;
```

## 3. Calculate the two local means

Use a half-width of 30° in both directions, then select the nine nearest wet centers on the sphere. Reuse the neighbor lists to check the second mean.

```matlab
near = grid_nearby_index(lon,lat,30);
window = convzz(data,near,ocean);
[spherical,neighbors] = knn_smooth(data,lon,lat,ocean,9);
assert(isequaln(spherical,convzz(data,neighbors,ocean)))
disp([window(1,end) spherical(1,end)])
```

## 4. Map the fractions and mark the nine centers

Gray cells are excluded. White circles show the nine selected centers. The western neighbor of the first column lies at 330°E on the right edge.

```matlab
fields = {data,window,spherical};
names = {'Presence','Coordinate window','Nine ocean centers'};
ax = style.axes(1,3,1230,365,true);
colormap(style.viridis);
for j = 1:3
    axes(ax(j)); z = fields{j}';
    imagesc(lon,lat,z,'AlphaData',isfinite(z)); axis xy; caxis([0 1]);
    set(gca,'Color',[.75 .75 .75]); hold on
    if j==3
        [i,k] = ind2sub(size(ocean),neighbors{1,end});
        scatter(lon(i),lat(k),75,'w','LineWidth',1.5);
    end
    style.panel(gca,j,names{j},0:90:270,-60:30:60,false,j>1);
end
style.scale(ax,'Active fraction');
style.save(gcf,'09_neighbor_selection');
```

![Map the fractions and mark the nine centers](figures/09_neighbor_selection.png)

## 5. Check ties at the poles

A second grid contains both poles. The target comes first. Equal distances are ordered by linear index. Validate each list and its mean against the stored values.

```matlab
f = load(fullfile(root,'test','fixtures','direct.mat'));
[s,nn] = knn_smooth(f.data,f.lon,f.lat,f.ocean,4);
assert(isequaln(s,f.smoothed) && isequal(nn,f.neighbors))
```

## What to look for

The window gives 1.00 at the selected northern center. Six of the nine nearest wet centers are active, giving 0.67. Example 13 traces the effect of a similar choice near a coast.
