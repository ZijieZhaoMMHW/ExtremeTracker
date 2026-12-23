%% 1. Set up the session
root = setup_extremetracker();
style = walkthrough_style();

%% 2. Read the fixed grid and average nearby values
f = load(fullfile(root,'test','fixtures','auxiliary.mat'));
near = grid_nearby_index(f.lon_aux,f.lat_aux,f.res);
smoothed = convzz(f.data,near,f.ocean);
assert(isequal(near,f.near) && isequaln(smoothed,f.smooth))
disp(smoothed(1,2))

%% 3. Plot the input, ocean mask and local mean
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

%% 4. Read the three real tracks and normalize them twice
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

%% 5. Plot three dates of the first track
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

%% 6. Check all five stages against the saved fields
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
