# 12 · How do 19 tracks fit inside six connected events?

[MATLAB index](README.md) · [Run the full script](code/walk_12_pacific.m) · [Julia notebook](../../notebooks/12_pacific_tracks.ipynb)

Compare daily overlap with direct connectivity in the eastern tropical Pacific from 1 May to 30 June 1997. Start with the same 61 daily masks and follow each occupied cell through the two calculations.

Run the steps in order from the repository root. Each figure uses the arrays computed above it.

## 1. Set up the session

Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Read the mask and isolate the regional boundaries

The half-degree crop spans 135°W to 75°W. Both trackers wrap longitude. Add an inactive column at each end to prevent false connections across the crop. Subtract one from padded longitude indices when returning to the original grid.

```matlab
f = load(fullfile(root,'data','cases','pacific.mat'));
lat = f.lat; lon = [f.lon(1)-0.5 f.lon f.lon(end)+0.5];
mask = false(numel(lon),numel(lat),size(f.mask,3));
mask(2:end-1,:,:) = f.mask;
dates = datenum(f.start,'yyyy-mm-dd')+(0:60);
disp(nnz(mask))
```

## 3. Run the three tracking rules

Keep initial patches of at least one cell and require five occupied days. Daily overlap preserves 19 histories. Six and 26 neighbors each give six events. Run one extra search with a one-day minimum to count all ten components.

```matlab
[overlap,audit] = mhwtrack(mask,lon,lat,1);
axial = track_mhw_3d_connected(mask,'Connectivity',6);
direct = track_mhw_3d_connected(mask,'Connectivity',26);
allPaths = track_mhw_3d_connected(mask,'MinDuration',1);
disp([numel(overlap) numel(axial) numel(direct) numel(allPaths)])
```

## 4. Assign a track ID to each cell and day

For overlap, pair each track’s longitude and latitude indices on each day. For connectivity, use the linear indices directly. Verify the retained footprints before comparing event IDs.

```matlab
byDay = zeros(size(mask),'uint16'); byPath = byDay;
for k = 1:numel(overlap)
    tr = overlap(k);
    for j = 1:numel(tr.day)
        x = double(tr.xloc{j}(:)); y = double(tr.yloc{j}(:));
        ids = sub2ind(size(mask),x,y,repmat(double(tr.day(j)),size(x)));
        byDay(ids) = k;
    end
end
for k = 1:numel(direct)
    byPath(vertcat(direct(k).idx3{:})) = k;
end
assert(isequal(byDay>0,byPath>0))
```

## 5. Compare identities on three dates

Read across each row, then compare the two maps for 9 June. Several neighboring patches in the top row belong to one teal event below. Colors identify tracks within each row.

```matlab
ax = style.axes(2,3,1180,625);
views = {byDay,byPath}; names = {'Overlap','Direct'}; days = [1 40 61];
for row = 1:2
    M = views{row}; n = double(max(M(:)));
    for col = 1:3
        d = days(col); axes(ax(row,col));
        imagesc(f.lon-360,lat,M(2:end-1,:,d)'); axis xy
        colormap(gca,[1 1 1;style.colors(1:n,:)]); caxis([-.5 n+.5]);
        label = [names{row} ', ' datestr(dates(d),'dd mmm')];
        style.panel(gca,3*(row-1)+col,label,-130:15:-85,-15:5:15,row==1,col>1);
    end
end
style.save(gcf,'12_pacific_identities');
```

![Compare identities on three dates](figures/12_pacific_identities.png)

## 6. Link each overlap history to its connected event

Look up the connected label at every occupied position of each overlap track. Each history must have one owner. The line color gives this owner and triangles mark recorded split days.

```matlab
parent = zeros(numel(overlap),1);
ax = style.axes(1,1,1100,620,false); ax.Position(3) = .74; hold on
for k = 1:numel(overlap)
    ids = unique(byPath(byDay==k)); assert(isscalar(ids) && ids>0)
    parent(k) = ids; tr = overlap(k);
    plot(tr.day([1 end]),[k k],'Color',style.colors(ids,:),'LineWidth',8);
    scatter(tr.split_day,k*ones(size(tr.split_day)),85,'k','^','filled');
end
disp(accumarray(parent,1)')
for k = 1:numel(direct)
    keys(k) = plot(NaN,NaN,'Color',style.colors(k,:),'LineWidth',8);
end
legend(keys,compose('Direct %d',1:numel(direct)),'Location','eastoutside');
set(gca,'YDir','reverse','XGrid','on'); yticks(1:19); ylim([.3 19.7]);
marks = [1 16 31 46 61]; xticks(marks); xticklabels(datestr(dates(marks),'dd mmm'));
xlim([.5 61.5]); xlabel('Date in 1997'); ylabel('Overlap track ID');
style.panel(gca,0,'Overlap tracks by connected component');
style.save(gcf,'12_pacific_lifetimes');
```

![Link each overlap history to its connected event](figures/12_pacific_lifetimes.png)

## 7. Check the daily assignment and saved results

The first two audit columns must agree. Columns 3–6 check for duplicates, missing and outside cells. Validate the histories and indexed tracks against the stored reference.

```matlab
assert(all(audit(:,1)==audit(:,2)) && ~any(any(audit(:,3:6))))
assert(isequal(audit(:,1),reshape(sum(sum(mask,1),2),[],1)))
ref = load(fullfile(root,'test','fixtures','case_pacific.mat'));
assert(isequaln(overlap,ref.overlap) && isequal(audit,ref.audit))
assert(isequaln(direct,ref.direct) && isequaln(axial,ref.axial))
for k = 1:numel(axial)
    ids = double(vertcat(axial(k).idx3{:}));
    owner = unique(byPath(ids));
    assert(isscalar(owner) && owner>0 && nnz(byPath==owner)==numel(ids))
end
disp([nnz(mask) nnz(byDay) nnz(mask)-nnz(byDay)])
```

## What to look for

Both definitions retain 199,070 of 199,131 cell-days. The six connected groups contain 13, 1, 2, 1, 1 and 1 overlap tracks. The crop limits both paths and lifetimes. These counts describe only the selected window.
