# 06 · Can a moving cell form a six-day event?

[MATLAB index](README.md) · [Run the full script](code/walk_06_motion.m) · [Julia notebook](../../notebooks/06_direct_motion.ipynb)

One cell moves east each day and alternates between two latitudes. The path crosses from 330°E to 0° on day 3. Successive footprints have no common cell.

Run the steps in order from the repository root. Each figure uses the arrays computed above it.

## 1. Set up the session

Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Create a six-day mask

Use 12 longitude columns and seven latitude rows. The occupied longitude indices are 11, 12, 1, 2, 3 and 4.

```matlab
mask = false(12,7,6);
for day = 1:6
    mask(mod(day+9,12)+1,3+mod(day,2),day) = true;
end
[x,y,t] = ind2sub(size(mask),find(mask));
disp([t x y])
```

## 3. Compare three definitions

Allow one-day components for the six-neighbor search. The 26-neighbor method keeps one six-day event. Six neighbors give six singletons. Daily overlap gives zero retained tracks after its five-day filter.

```matlab
t26 = track_mhw_3d_connected(mask,'Connectivity',26);
t6 = track_mhw_3d_connected(mask,'Connectivity',6,'MinDuration',1);
overlap = mhwtrack(mask,0:30:330,-3:3,1);
cc = bwconncomp_periodic_lon(mask,26);
assert(cc.NumObjects==1 && numel(t26)==1 && numel(t6)==6 && isempty(overlap))
disp([numel(t26) numel(t6) numel(overlap)])
```

## 4. Plot the path across 0°

Unwrap the longitude labels so the trajectory runs continuously across the dashed seam. Numbers give the local day. Color identifies a component within each panel.

```matlab
ax = style.axes(1,2,1070,380);
groups = {t26,t6}; names = {'26 neighbors','6 neighbors'};
colors = [.25 .41 .88;1 .55 0;.18 .55 .34;.5 0 .5;.86 .08 .24;.85 .65 .13];
for j = 1:2
    lab = zeros(size(mask)); tracks = groups{j};
    for k = 1:numel(tracks)
        lab(vertcat(tracks(k).idx3{:})) = k;
    end
    axes(ax(j)); xx = 300+30*(t-1); yy = y-4;
    plot(xx,yy,'Color',[.7 .7 .7]); hold on; xline(345,'--');
    scatter(xx,yy,750,colors(lab(mask),:),'filled');
    text(xx,yy,string(t),'Color','w','FontSize',16,'HorizontalAlignment','center');
    axis([285 465 -1.4 .4]);
    style.panel(gca,j,names{j},300:30:450,[-1 0],false,j>1);
end
style.save(gcf,'06_direct_motion');
```

![Plot the path across 0°](figures/06_direct_motion.png)

## 5. Check the indexed tracks

Repeat both connectivity settings for eight reference masks. Compare daily memberships, including an empty mask, a periodic diagonal and a bounded latitude edge.

```matlab
f = load(fullfile(root,'test','fixtures','direct.mat'));
conn = [6 26];
for j = 1:2
    for i = 1:numel(f.masks)
        tr = track_mhw_3d_connected(f.masks{i},'Connectivity',conn(j),'MinDuration',1);
        assert(isequaln(tr,f.outputs{i,j}))
    end
end
```

## What to look for

The six occupied cells are identical in both panels. A single diagonal step changes which dates can share an event ID.
