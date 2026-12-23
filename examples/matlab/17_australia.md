# 17 · When does the Australian heatwave peak?

[MATLAB index](README.md) · [Run the full script](code/walk_17_australia.m) · [Julia notebook](../../notebooks/17_australia_era5.ipynb)

Use a [published atmospheric heatwave track](https://github.com/ZijieZhaoMMHW/MHW_tracking/tree/cc36f494930b023dcdeed8f0476cd9e599877cc4/examples/AustraliaHW) and ERA5 daily 2 m air temperature anomalies from 4–16 January 2013. Compare the geographic footprint with the same field in a moving reference frame.

Run the steps in order from the repository root. Each figure uses the arrays computed above it.

## 1. Set up the session

Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Read the supplied track and regional temperature field

Calendar days count from 1 January 1982. Slice 1 of this regional field corresponds to the first day of the supplied track. Only dates and cell pairs are supplied, so leave the origin and split history unspecified.

```matlab
f = load(fullfile(root,'data','cases','australia_2013.mat'));
lon = f.lon_used; lat = f.lat_used;
area = f.area_used; anomaly = f.data_anom; tr = f.tracks;
dates = datenum(1982,1,1)+double(tr.day(:))-1;
assert(dates(1)==datenum(2013,1,4) && dates(end)==datenum(2013,1,16))
```

## 3. Rebuild the daily footprints and find the peak

Pair the two index lists on each date. Sum the temperature anomaly times the area of each occupied cell in K km². The maximum is sensitive to both temperature and footprint size. Verify that the footprint forms one connected event.

```matlab
mask = false(size(anomaly)); score = zeros(1,13); extent = zeros(1,13);
for j = 1:13
    ids = sub2ind(size(area),double(tr.xloc{j}(:)),double(tr.yloc{j}(:)));
    field = double(anomaly(:,:,j));
    mask(ids+(j-1)*numel(area)) = true;
    extent(j) = sum(area(ids))/1e6;
    score(j) = sum(field(ids).*area(ids));
end
replay = track_mhw_3d_connected(mask);
assert(numel(replay)==1 && isequal(sort(double(vertcat(replay.idx3{:}))),find(mask)))
[~,peak] = max(score); disp(datestr(dates(peak),29))
```

## 4. Plot the daily area and integrated anomaly

Mark the maximum integrated anomaly in orange on both curves. The peak occurs on day 4, 7 January.

```matlab
ax = style.axes(1,2,1100,390,false,128);
fields = {extent,score/1e6}; units = {'Million km²','Million K km²'};
names = {'Heatwave area','Area-integrated anomaly'};
for k = 1:2
    axes(ax(k)); plot(1:13,fields{k},'.-','LineWidth',2,'MarkerSize',21);
    hold on; scatter(peak,fields{k}(peak),120,[.85 .325 .098],'filled');
    xticks(1:3:13); xticklabels(datestr(dates(1:3:13),'dd mmm'));
    grid on; ylabel(units{k}); style.panel(gca,k,names{k});
end
style.save(gcf,'17_australia_peak');
```

![Plot the daily area and integrated anomaly](figures/17_australia_peak.png)

## 5. Normalize the surrounding field

Use flag 1, a disk radius of 2 R, resolution 50 and a 223 km source buffer. Disable extrapolation. The radius R is 1,988.34 km. The five stages land exactly on days 1, 4, 7, 10 and 13.

```matlab
[r,snapshots,stages,x,y] = spn(tr,lon,lat,anomaly,1,2,50,'none',223);
daily = snapshots{1};
assert(isequaln(stages,daily(:,:,1:3:end)))
fprintf('R = %.2f km\n',r)
```

## 6. Compare onset, peak and end

The upper panels use the original coordinates and the black event outline. Plot the lower panels with the returned polar coordinates scaled to 2 R. The dashed circle marks one R. All panels share the same color scale.

```matlab
ax = style.axes(2,3,1160,775,true); colormap(style.balance);
days = [1 peak 13]; names = {'Onset','Peak','End'};
for k = 1:3
    j = days(k); axes(ax(1,k));
    imagesc(lon,lat,anomaly(:,:,j)'); axis xy; caxis([-10 10]); hold on
    contour(lon,lat,double(mask(:,:,j))',[.5 .5],'k','LineWidth',1.5);
    xlim([100 165]); ylim([-52 -8]);
    style.panel(gca,k,datestr(dates(j),'dd mmm yyyy'),110:15:155,-50:10:-10,false,k>1);
    axes(ax(2,k)); pcolor(2*x,2*y,daily(:,:,j)); shading flat; axis equal
    axis([-2.05 2.05 -2.05 2.05]); caxis([-10 10]); hold on
    theta = linspace(0,2*pi,180); plot(cos(theta),sin(theta),'k--','LineWidth',1.1);
    xlabel('East / R'); xticks(-2:2:2); yticks(-2:2:2);
    if k==1, ylabel('North / R'); else, yticklabels({}); end
    style.panel(gca,k+3,names{k});
end
style.scale(ax,'2 m air anomaly (K)');
style.save(gcf,'17_australia_moving_disk');
```

![Compare onset, peak and end](figures/17_australia_moving_disk.png)

## 7. Check the timing and sampled fields

Compare the reconstructed track, daily snapshots, normalized fields and radius with the stored reference. The second stage must reproduce the actual peak day.

```matlab
ref = load(fullfile(root,'test','fixtures','case_australia.mat'));
assert(isequaln(replay,ref.replay) && abs(r-ref.r)<1e-8)
assert(isequaln(stages(:,:,2),daily(:,:,peak)))
assert(isequaln(daily,ref.daily) && isequaln(stages,ref.stages))
```

## What to look for

The integrated anomaly peaks one quarter of the way through the event. A composite using only the middle day would miss the maximum in this case.
