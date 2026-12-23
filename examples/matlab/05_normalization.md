# 05 · What changes when the sampling disk follows an event?

[MATLAB index](README.md) · [Run the full script](code/walk_05_normalization.m) · [Julia notebook](../../notebooks/05_auxiliary_spn.ipynb)

First check local smoothing on a small grid. Then normalize three surface tracks from the 731-day record. The input field has no confirmed physical units, so the disk colors show field values.

Run the steps in order from the repository root. Each figure uses the arrays computed above it.

## 1. Set up the session

Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Read the fixed grid and average nearby values

A 2° half-width reaches across 0° longitude. The ocean mask selects the centers to evaluate. Missing neighbors are omitted. At 0°, 0°, five finite values yield a mean of 7. The original longitudes are irregularly spaced, so the maps use indices.

```matlab
f = load(fullfile(root,'test','fixtures','auxiliary.mat'));
near = grid_nearby_index(f.lon_aux,f.lat_aux,f.res);
smoothed = convzz(f.data,near,f.ocean);
assert(isequal(near,f.near) && isequaln(smoothed,f.smooth))
disp(smoothed(1,2))
```

## 3. Plot the input, ocean mask and local mean

Compare the missing cells with the land center in the middle panel. A missing observation can still have a finite local mean if neighboring values are available.

```matlab
ax = style.axes(1,3,1210,465,false,70); colormap(style.viridis);
values = {f.data,double(f.ocean),smoothed};
names = {'Input field','Ocean mask','Local mean'};
for k = 1:3
    axes(ax(k)); z = values{k}';
    imagesc(z,'AlphaData',isfinite(z)); axis xy; set(gca,'Color',[.82 .82 .82]);
    xticks(1:6); yticks(1:3); xlabel('Longitude index');
    if k==1, ylabel('Latitude index'); else, yticklabels({}); end
    b = colorbar('southoutside'); b.FontSize = 14;
    if k==2, b.Ticks = [0 1]; b.TickLabels = {'Land','Ocean'}; end
    if k==1, b.Ticks = 4:4:16; end
    if k==3, b.Ticks = 8:2:16; end
    style.panel(gca,k,names{k});
end
style.save(gcf,'05_smoothing');
```

![Plot the input, ocean mask and local mean](figures/05_smoothing.png)

## 4. Read the three real tracks and normalize them twice

Use the original field in the real track files for this independent calculation. Flag 0 fills the exterior of the daily footprint with zero. Flag 1 keeps surrounding values. Use a 100 × 100 polar grid with no extrapolation. Verify radii, daily fields, disk coordinates and normalized stages against the stored references.

```matlab
for flag = 0:1
    f = load(fullfile(root,'test','fixtures',sprintf('spn_real_%d.mat',flag)));
    [r,daily,stages,x,y] = spn(f.tr,f.lon,f.lat,f.anomaly,flag,1,100,'none');
    assert(max(abs(r(:)-f.radius(:)))<1e-8)
    assert(isequaln(daily,f.snapshots) && isequaln(stages,f.normalized))
    assert(isequal(x,f.xunit) && isequal(y,f.yunit))
    snapshots{flag+1} = daily;
    if flag==0, normalized = stages; reference = f.normalized; end
end
disp(round(r(:)',2))
```

## 5. Plot three dates of the first track

The radii are 103.02, 138.90 and 287.40 km. Plot finite values at the actual polar coordinates for the first track. The upper row includes the imposed zeros. Gray denotes unavailable samples. The color limits are shared.

```matlab
days = f.tr(1).day; selected = [1 round((1+numel(days))/2) numel(days)];
allValues = [snapshots{1}{1}(:);snapshots{2}{1}(:)];
limits = [min(allValues,[],'omitnan') max(allValues,[],'omitnan')];
ax = style.axes(2,3,1120,780,true); colormap(style.viridis);
rows = {'Event only','Full field'};
for row = 1:2
    for col = 1:3
        j = selected(col); z = snapshots{row}{1}(:,:,j); ok = isfinite(z);
        axes(ax(row,col)); scatter(x(ok),y(ok),6,z(ok),'filled');
        axis equal; axis([-1.03 1.03 -1.03 1.03]); caxis(limits);
        set(gca,'Color',[.82 .82 .82]); xticks(-1:1); yticks(-1:1);
        if row==2, xlabel('x / R'); else, xticklabels({}); end
        if col==1, ylabel([rows{row} '   y / R']); else, yticklabels({}); end
        style.panel(gca,3*(row-1)+col,sprintf('Day %d',days(j)));
    end
end
style.scale(ax,'Field value');
style.save(gcf,'05_spn_spatial');
```

![Plot three dates of the first track](figures/05_spn_spatial.png)

## 6. Check all five stages against the saved fields

Compare the event-only fields with the stored reference. The upper row shows each stage. The lower row shows finite differences on a scale of 10⁻¹⁴. Floating-point rounding can create small differences. Check missing and zero locations separately.

```matlab
assert(isequal(isnan(normalized),isnan(reference)))
assert(isequal(normalized==0,reference==0))
ax = style.axes(2,5,1410,645,true);
for j = 1:5
    field = normalized(:,:,j,1); res = (field-reference(:,:,j,1))*1e14;
    for row = 1:2
        axes(ax(row,j)); z = field;
        if row==2, z = res; end
        ok = isfinite(z); scatter(x(ok),y(ok),4,z(ok),'filled');
        axis equal; axis([-1.03 1.03 -1.03 1.03]);
        set(gca,'Color',[.82 .82 .82]); xticks(-1:1); yticks(-1:1);
        if row==1
            colormap(gca,style.viridis); caxis(limits); xticklabels({});
            label = sprintf('t = %g',(j-1)/4);
        else
            colormap(gca,style.balance); caxis([-1 1]); xlabel('x / R');
            label = 'Residual';
        end
        if j==1, ylabel('y / R'); else, yticklabels({}); end
        style.panel(gca,5*(row-1)+j,label);
    end
end
style.scale(ax(1,:),'Field value');
style.scale(ax(2,:),'Residual (10^{-14})');
style.save(gcf,'05_spn_normalized_and_residual');
```

![Check all five stages against the saved fields](figures/05_spn_normalized_and_residual.png)

## What to look for

The first track spans six days. Its normalized midpoint averages days 3 and 4. A zero introduced by the boundary rule has a different interpretation from an unavailable sample. Example 12 changes the interpolation buffer while keeping the sampled disk fixed.
