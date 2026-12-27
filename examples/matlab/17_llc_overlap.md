# 17 · Following a subsurface heatwave across LLC tiles

[MATLAB index](README.md) · [Run the full script](code/walk_17_llc_overlap.m) · [Julia notebook](../../notebooks/17_llc_overlap.ipynb)

How does the track change when we disconnect neighboring tiles? Use the North Atlantic ECCOv4r4 mask from 2–26 March 1995. Compare direct connectivity with daily volume overlap, then switch off the seam table and measure the change.

The input contains four selected events from Example 14. Run the steps in order from the repository root. All data are bundled.

## 1. Set up the session

Load the tracking and plotting functions. The two maps use the same coordinates and date.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Read the occupied cells

Keep all 13 tiles in their native orientation. Use the saved positions to construct a binary mask, without regridding or smoothing. Leave the archived labels out of both trackers. Each occupied index represents one cell at one depth on one day.

```matlab
f = load(fullfile(root,'data','cases','llc.mat'));
dims = double(f.dims(:)'); idx = double(f.indices(:));
mask = false(dims); mask(idx) = true;
assert(issorted(idx) && nnz(mask)==numel(idx) && numel(idx)==3057)
[~,~,tile,z,day] = ind2sub(dims,idx);
x = double(f.lon(:));
y = double(f.lat(:)); depth = double(f.depth(:));
dates = datenum(f.start,'yyyy-mm-dd')+(0:dims(end)-1);
disp([dims nnz(mask)])
```

## 3. Compare two tracking rules

Join contacts across LLC tiles before applying the daily size filter. Direct connectivity follows any connected path. Daily overlap links consecutive volumes when their shared voxels cover at least half of the smaller footprint. First lower the daily minimum to one voxel to keep the full mask. Then restore the default of 125. All runs require five days.

Expect 4 connected events and 7 overlap tracks. The default size filter leaves one track with 2,131 voxel-days.

```matlab
edges = load_seam_edges();
direct = track_mhw_4d_llc(mask,edges,'Verbose',false);
[tracks,info] = track_mhw_4d_overlap_llc(mask,edges,'MinVoxels',1);
filtered = track_mhw_4d_overlap_llc(mask,edges);
assert(isequal([numel(direct) numel(tracks) numel(filtered)],[4 7 1]))
assert(sum(filtered.nvoxels)==2131 && isequal(info.daily(:,1),info.daily(:,2)))
for group = {direct,tracks,filtered}
    n = sum(arrayfun(@(t) sum(double(t.nvoxels)),group{1}));
    fprintf('Tracks = %d, voxel-days = %d\n',numel(group{1}),n);
end
```

## 4. Identify the tracks inside the largest connected event

Assign every input index to exactly one event under each method. Select the largest connected event and rank the overlap tracks inside it by total voxel-days. The three tracks contain 1,437, 1,050 and 320 voxel-days. Trace each track across the whole window and check that it stays inside that event.

```matlab
owner = zeros(numel(idx),2); groups = {direct,tracks};
for col = 1:2
    group = groups{col};
    for k = 1:numel(group)
        ids = double(vertcat(group(k).idx5{:}));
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
assert(isequal(ranked>0,inside) && nnz(inside)==2807)
assert(isequal(sizes(:)',[1437,1050,320]))
disp(sizes(:)')
```

## 5. Map the same depth on the same day

On 13 March 1995 the layer centered at 814.47 m contains 68 cells in the largest event. The left panel uses one color for the connected event. On the right, teal marks the largest overlap track and orange the second largest. The third track lies outside this layer. The dashed line marks the local boundary between tiles 11 and 3. The four orange cells west of the line lie on tile 11. Each symbol marks a native cell center.

```matlab
shown = inside & day==12 & z==4;
assert(nnz(shown)==68 && isequal(unique(ranked(shown)),[1;2]))
assert(strcmp(datestr(dates(12),'yyyy-mm-dd'),'1995-03-13'))
ax = style.axes(1,2,1180,515);
titles = {'Direct connectivity','Daily overlap'};
for col = 1:2
    axes(ax(col)); hold on
    xlim([-39.6,-27.3]); ylim([25.4,34.6]); xline(-38,'k--','LineWidth',1.6);
    colors = style.colors(3,:);
    if col==2, colors = style.colors(ranked(shown),:); end
    scatter(x(shown),y(shown),212,colors,'o','filled');
    style.panel(gca,col,titles{col},-38:2:-28,26:2:34,false,col==2);
end
style.save(gcf,'17_llc_maps');
```

![Map the same depth on the same day](figures/17_llc_maps.png)

## 6. Disable the seams and trace the crossing

Identify the track that occupies both tiles. Then repeat daily overlap with an empty seam table. The same 3,057 voxel-days now form eight tracks. Compare index sets even when track IDs change. Check how many records of the original crossing end up in each new track.

```matlab
crossing = ranked==2;
assert(isequal(unique(tile(crossing)),[3;11]) && nnz(crossing & tile==11)==30)
isolated = track_mhw_4d_overlap_llc(mask,zeros(0,2),'MinVoxels',1);
groups = arrayfun(@(t) double(vertcat(t.idx5{:})),isolated,'UniformOutput',false);
assert(numel(groups)==8 && isequal(sort(vertcat(groups{:})),idx))
shared = cellfun(@(g) numel(intersect(idx(crossing),g)),groups);
assert(isequal(sort(shared(shared>0)),[30;1020]))
disp(sort(cellfun(@numel,groups(:)))')
```

## 7. Follow the tracks through March

Count the occupied voxels of all three overlap tracks on each day. The right panel isolates the tile 11 contribution to the orange track. That contribution peaks at only four cells. Empty days count as zero. Counts give equal weight to every voxel regardless of its physical volume.

```matlab
days = 1:numel(dates);
counts = zeros(numel(days),3); west = zeros(numel(days),1);
for d = days
    for r = 1:3, counts(d,r) = nnz(day==d & ranked==r); end
    west(d) = nnz(day==d & crossing & tile==11);
end
assert(isequal(sum(counts,1),sizes(:)'))
assert(sum(west)==30 && max(west)==4 && isequal(find(west)',6:16))
ax = style.axes(1,2,1180,480,false,54);
marks = round(linspace(1,numel(days),5));
axes(ax(1)); hold on
palette = style.colors([1 2 5],:);
for r = 1:3, plot(days,counts(:,r),'Color',palette(r,:),'LineWidth',3); end
legend({'Track 1','Track 2','Track 3'},'Location','northeast','FontSize',12);
ylabel('Voxels'); axis([0 26 0 100]);
style.panel(gca,1,'Daily track sizes');
axes(ax(2)); bar(days,west,'FaceColor',style.colors(2,:),'EdgeColor','none');
axis([0 26 0 4.5]); yticks(0:4);
style.panel(gca,2,'Track 2 on tile 11');
set(ax,'XTick',marks,'XTickLabel',datestr(dates(marks),'dd mmm'),'YGrid','on');
style.save(gcf,'17_llc_history');
```

![Follow the tracks through March](figures/17_llc_history.png)

## What to look for

The orange track spans 4–22 March and occupies both tiles from 7 to 17 March. Its 1,050 voxel-days include 1,020 on tile 3 and 30 on tile 11. Disabling the seam also changes how neighboring voxels are assigned during mergers. The results describe these selected records only. The tracking input contains no information about events omitted from the excerpt.

## Watch the event in three dimensions

Follow the largest connected event from 2 to 23 March. Watch the orange track cross the dashed boundary at 38°W from 7 to 17 March. On 13 March the purple track occupies six columns at depth. Only three are visible in purple from above.

![Three North Atlantic histories share one connected event, with the orange track extending onto tile 11.](../../notebooks/animations/17_llc_overlap.gif)

Both panels show the same occupied cells each day. Blue marks one connected event. Colors on the right follow individual overlap tracks. The top plane shows the shallowest occupied cell in each column.
