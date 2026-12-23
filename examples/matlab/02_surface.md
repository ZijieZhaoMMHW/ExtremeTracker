# 02 · Track 731 days of surface heatwaves

[MATLAB index](README.md) · [Run the full script](code/walk_02_surface.m) · [Julia notebook](../../notebooks/02_real_3d.ipynb)

Count persistent events in a 400 × 160 × 731 field, then follow one event through time. The record has no supplied calendar origin, so the horizontal time axes use day numbers.

Run the steps in order from the repository root. Each figure uses the arrays computed above it.

## 1. Set up the session

Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Read the field and coordinates

The files at the repository root use longitude × latitude × day order. For this field, only finite positive values indicate a heatwave. NaN, zero and negative values are inactive. The resulting mask contains **1,823,266 active cell-days**.

```matlab
folder = getenv('MHW_DATA_DIR');
if isempty(folder), folder = root; end
a = load(fullfile(folder,'mhw_ts.mat'));
g = load(fullfile(folder,'lonlatoi.mat'));
lon = g.lon_used; lat = g.lat_used;
mask = isfinite(a.mhw_ts) & a.mhw_ts>0;
assert(isequal(size(mask),[400 160 731]) && nnz(mask)==1823266)
clear a
```

## 3. Track daily patches

Keep initial patches of at least four cells and link days when overlap reaches 50% of the smaller patch. This benchmark preserves periodic longitude on a regional crop. For an isolated crop use the inactive margins in example 14. The five-day filter retains **4,277 events**.

```matlab
[tracks,audit] = mhwtrack(mask,lon,lat,4);
assert(numel(tracks)==4277 && ~any(any(audit(:,3:6))))
fprintf('%d events, peak %d active before filtering\n',numel(tracks),max(audit(:,7)))
```

## 4. Map occurrence and plot daily coverage

Divide each cell’s active days by 731. The right panel counts active input cells before filtering. A day with many cells may contain just a few large events.

```matlab
frequency = mean(mask,3);
daily = reshape(sum(sum(mask,1),2),[],1);
ax = style.axes(1,2,1150,375,false,210);
colormap(style.viridis);
axes(ax(1)); imagesc(lon,lat,frequency'); axis xy; caxis([0 max(frequency(:))]);
style.scale(ax(1),'Fraction of days');
style.panel(gca,1,'MHW occurrence',90:20:170,-50:10:-30);
axes(ax(2)); plot(daily,'Color',[.25 .41 .88],'LineWidth',2.2); grid on
xlim([1 731]); xlabel('Day index'); ylabel('Grid cells'); style.panel(gca,2,'Daily coverage');
style.save(gcf,'02_real_occurrence');
```

![Map occurrence and plot daily coverage](figures/02_real_occurrence.png)

## 5. Compare duration with cumulative coverage

Count occupied dates for each track. Sum its daily footprint sizes to obtain cell-days. Logarithmic vertical scales keep rare long events visible.

```matlab
duration = arrayfun(@(t) numel(t.day),tracks);
coverage = arrayfun(@(t) sum(cellfun(@numel,t.xloc)),tracks);
ax = style.axes(1,2,1110,435,false,135);
axes(ax(1)); histogram(duration,4.5:1:max(duration)+.5,'FaceColor',[.25 .41 .88]);
set(gca,'YScale','log'); grid on; xlabel('Occupied days'); ylabel('Events');
style.panel(gca,1,'Event duration');
axes(ax(2)); scatter(duration,coverage,14,[1 .55 0],'filled','MarkerFaceAlpha',.4);
set(gca,'YScale','log'); grid on; xlabel('Occupied days'); ylabel('Cell-days');
style.panel(gca,2,'Cumulative coverage');
style.save(gcf,'02_real_event_statistics');
```

![Compare duration with cumulative coverage](figures/02_real_event_statistics.png)

## 6. Choose a track and follow its footprint

Among events lasting 7–30 days, select the one with the most cell-days. Pair longitude and latitude indices element by element. Gray shows all active cells, red shows the selected track. The curve below counts only its cells.

```matlab
candidates = find(duration>=7 & duration<=30);
[~,k] = max(coverage(candidates)); id = candidates(k);
event = tracks(id);
assert(id==2204 && coverage(id)==7607 && event.day(1)==379 && event.day(end)==405)
chosen = round(linspace(1,numel(event.day),4));
ax = style.axes(3,2,1150,840,false,25);
red = [.86 .08 .24]; colormap([1 1 1;.82 .82 .82]);
for p = 1:4
    row = ceil(p/2); col = mod(p-1,2)+1;
    j = chosen(p); day = event.day(j);
    axes(ax(row,col)); imagesc(lon,lat,mask(:,:,day)'); axis xy; hold on
    scatter(lon(event.xloc{j}),lat(event.yloc{j}),6,red,'filled');
    style.panel(gca,p,sprintf('Day %d',day),90:20:170,-50:10:-30,row==1,col>1);
end
pos = ax(3,1).Position; pos(3) = sum(ax(3,2).Position([1 3]))-pos(1);
delete(ax(3,2)); axes(ax(3,1)); set(gca,'Position',pos);
plot(event.day,cellfun(@numel,event.xloc),'.-','Color',red,'LineWidth',2,'MarkerSize',17);
grid on; xlim([event.day(1)-1 event.day(end)+1]); xlabel('Day index'); ylabel('Grid cells');
style.panel(gca,5,sprintf('Size of event %d',id));
style.save(gcf,'02_real_event_evolution');
```

![Choose a track and follow its footprint](figures/02_real_event_evolution.png)

## 7. Check the complete event records

If the large reference in `validation/results` is available, verify every track field. The reference is optional. The checks above also work with the bundled input alone.

```matlab
file = fullfile(root,'validation','results','matlab_real_positive.mat');
if isfile(file)
    ref = load(file,'tracks','audit');
    assert(isequaln(tracks,ref.tracks) && isequal(audit,ref.audit))
else
    disp('Optional full reference unavailable')
end
```

## What to look for

Event 2,204 spans days 379–405 and covers 7,607 cell-days. The peak of 130 simultaneous tracks comes from column 7 of the daily audit, before the duration filter. Compare this with the number of active cells on the same day. The two quantities measure different aspects of the field.
