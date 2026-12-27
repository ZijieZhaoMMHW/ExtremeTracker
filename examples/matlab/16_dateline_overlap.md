# 16 · Two tracks inside one Southern Ocean event

[MATLAB index](README.md) · [Run the full script](code/walk_16_dateline_overlap.m) · [Julia notebook](../../notebooks/16_dateline_overlap.ipynb)

Can two subsurface heatwaves touch and still have separate histories? Compare direct connectivity and daily volume overlap across 180° from 17 July to 4 August 1995. Follow the largest connected event through a horizontal layer and a vertical section.

The ECCOv4r4 mask contains three selected events from Example 13. Run the steps in order from the repository root. All data are bundled.

## 1. Set up the session

Load the tracking and plotting functions. The two maps use the same coordinates and date.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Read the occupied cells

Keep the full 720-column longitude axis. Use the saved positions to construct a binary mask without smoothing. Convert longitude to 0–360° only for display. Leave the archived labels out of both trackers. Each occupied index represents one cell at one depth on one day.

```matlab
f = load(fullfile(root,'data','cases','dateline.mat'));
dims = double(f.dims(:)'); idx = double(f.indices(:));
mask = false(dims); mask(idx) = true;
assert(issorted(idx) && nnz(mask)==numel(idx) && numel(idx)==9937)
[i,~,z,day] = ind2sub(dims,idx);
x = mod(double(f.lon(:)),360);
y = double(f.lat(:)); depth = double(f.depth(:));
dates = datenum(f.start,'yyyy-mm-dd')+(0:dims(end)-1);
disp([dims nnz(mask)])
```

## 3. Compare two tracking rules

Enable periodic longitude explicitly for the overlap tracker. Its default is bounded longitude. Direct connectivity follows any connected path. Daily overlap links consecutive volumes when their shared voxels cover at least half of the smaller footprint. First lower the daily minimum to one voxel to keep the full mask. Then restore the default of 125. All runs require five days.

Expect 3 connected events and 4 overlap tracks. The default size filter leaves one track with 8,764 voxel-days.

```matlab
direct = track_mhw_4d_lonlat(mask,'Verbose',false);
[tracks,info] = track_mhw_4d_overlap(mask,'PeriodicLon',true,'MinVoxels',1);
filtered = track_mhw_4d_overlap(mask,'PeriodicLon',true);
assert(isequal([numel(direct) numel(tracks) numel(filtered)],[3 4 1]))
assert(sum(filtered.nvoxels)==8764 && isequal(info.daily(:,1),info.daily(:,2)))
for group = {direct,tracks,filtered}
    n = sum(arrayfun(@(t) sum(double(t.nvoxels)),group{1}));
    fprintf('Tracks = %d, voxel-days = %d\n',numel(group{1}),n);
end
```

## 4. Identify the tracks inside the largest connected event

Assign every input index to exactly one event under each method. Select the largest connected event and rank the overlap tracks inside it by total voxel-days. The two tracks contain 5,766 and 3,038 voxel-days. Trace each track across the whole window and check that it stays inside that event.

```matlab
owner = zeros(numel(idx),2); groups = {direct,tracks};
for col = 1:2
    group = groups{col};
    for k = 1:numel(group)
        ids = double(vertcat(group(k).idx4{:}));
        [found,pos] = ismember(ids,idx);
        assert(all(found) && numel(unique(pos))==numel(pos) && ~any(owner(pos,col)))
        owner(pos,col) = k;
    end
end
assert(all(owner(:)>0))
[~,big] = max(arrayfun(@(t) sum(double(t.nvoxels)),direct));
inside = owner(:,1)==big;
order = unique(owner(inside,2));
[sizes,perm] = sort(arrayfun(@(t) sum(double(t.nvoxels)),tracks(order)),'descend');
order = order(perm);
[~,ranked] = ismember(owner(:,2),order);
assert(isequal(ranked>0,inside) && nnz(inside)==8804)
assert(isequal(sizes(:)',[5766,3038]))
disp(sizes(:)')
```

## 5. Map the same depth on the same day

On 28 July 1995 the layer centered at 95.10 m contains 72 cells in the largest event. The left panel uses one color for the connected event. On the right, teal marks the largest overlap track and orange the second largest. The dashed line marks 180°. The two tracks touch at this depth. Each square marks a half-degree cell center.

```matlab
shown = inside & day==12 & z==10;
assert(nnz(shown)==72 && isequal(unique(ranked(shown)),[1;2]))
assert(strcmp(datestr(dates(12),'yyyy-mm-dd'),'1995-07-28'))
ax = style.axes(1,2,1180,510);
titles = {'Direct connectivity','Daily overlap'};
for col = 1:2
    axes(ax(col)); hold on
    xlim([175.5,184.5]); ylim([-62.4,-58.6]); xline(180,'k--','LineWidth',1.6);
    colors = style.colors(3,:);
    if col==2, colors = style.colors(ranked(shown),:); end
    scatter(x(shown),y(shown),294,colors,'s','filled');
    style.panel(gca,col,titles{col},176:2:184,-62:1:-59,false,col==2);
end
style.save(gcf,'16_dateline_maps');
```

![Map the same depth on the same day](figures/16_dateline_maps.png)

## 6. Follow the two tracks below the surface

Cut through 60.75°S on 28 July. The vertical section shows how the teal and orange tracks occupy different depths within the same connected event. The right panel counts their voxels across all latitudes and layers. Depth increases downward. A voxel count gives equal weight to cells with different layer thicknesses.

```matlab
section_mask = inside & day==12 & y==-60.75;
days = 1:numel(dates); counts = zeros(numel(days),2);
for d = days
    for r = 1:2, counts(d,r) = nnz(day==d & ranked==r); end
end
assert(isequal(sum(counts,1),sizes(:)') && sum(counts(12,:))==1100)
ax = style.axes(1,2,1220,500,false,106);
axes(ax(1)); hold on
axis([175.5 184.5 -5 185]); set(gca,'YDir','reverse');
xline(180,'k--','LineWidth',1.6);
scatter(x(section_mask),depth(z(section_mask)),116, ...
    style.colors(ranked(section_mask),:),'s','filled');
style.panel(gca,1,'Section at 60.75°S',176:2:184,0:40:160);
yticklabels(string(0:40:160)); ylabel('Depth (m)');
axes(ax(2)); hold on
for r = 1:2, plot(days,counts(:,r),'Color',style.colors(r,:),'LineWidth',3); end
marks = round(linspace(1,numel(days),5));
axis([0 20 0 800]); set(gca,'YGrid','on'); ylabel('Voxels');
xticks(marks); xticklabels(datestr(dates(marks),'dd mmm'));
legend({'Track 1','Track 2'},'Location','northwest','FontSize',13);
style.panel(gca,2,'Daily track sizes');
style.save(gcf,'16_dateline_depth');
```

![Follow the two tracks below the surface](figures/16_dateline_depth.png)

## 7. Check the first day and the size threshold

The two tracks begin on 22 July with 32 and 8 voxels. Both fall below the default 125-voxel threshold that day. Compare all four complete track memberships with the independent reference labels, allowing IDs to differ.

```matlab
assert(isequal(counts(6,:),[32 8]) && dates(6)==datenum(1995,7,22))
ref = load(fullfile(root,'test','fixtures','sun_overlap_4d.mat'));
group = ref.case1(:);
for k = 1:numel(tracks)
    ids = idx(owner(:,2)==k);
    key = unique(group(owner(:,2)==k));
    assert(isscalar(key) && isequal(ids,idx(group==key)))
end
disp('All four reference memberships match.')
```

## What to look for

Both methods retain all 9,937 voxel-days when the daily minimum is one. Within the largest event, the two overlap tracks preserve separate identities through contact. With the default daily minimum the small initial objects disappear and the tracker returns one 8,764-voxel-day track. The size filter can change the history of a large event. These results apply to the selected records in this window.

## Watch the event in three dimensions

Follow the largest connected event from 22 July to 4 August. On 28 July the two tracks touch near 95 m. That day all 372 orange voxels lie beneath teal cells. The top view alone hides the entire orange track. The dashed line marks 180°.

![One blue Southern Ocean event separates into teal and orange histories at different depths.](../../notebooks/animations/16_dateline_overlap.gif)

Both panels show the same occupied cells each day. Blue marks one connected event. Colors on the right follow individual overlap tracks. The top plane shows the shallowest occupied cell in each column.
