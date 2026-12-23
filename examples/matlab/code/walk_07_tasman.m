%% 1. Set up the session
root = setup_extremetracker();
style = walkthrough_style();

%% 2. Read the track, coordinates and SST anomalies
folder = getenv('MHW_TASMAN_DATA_DIR');
if isempty(folder), folder = fullfile(root,'data','tasman_sea'); end
s = load(fullfile(folder,'tracks_tas.mat'));
track = s.tracks;
coords = load(fullfile(folder,'lonlat_used.mat'));
lon = coords.lon_used; lat = coords.lat_used;
a = load(fullfile(folder,'data_anom.mat'));
anomaly = a.data_anom;
dates = datenum(1982,1,1) + double(track.day(:)) - 1;
assert(isequal(size(anomaly),[400 160 230]) && all(diff(track.day)==1))
assert(dates(1)==datenum(2015,10,3) && dates(end)==datenum(2016,5,19))
fprintf('%s to %s, %d split records\n',datestr(dates(1),29),datestr(dates(end),29),numel(track.split_day))

%% 3. Plot the daily footprint and mean SST anomaly
dailySize = cellfun(@numel,track.xloc);
meanSST = nan(230,1);
footprint = false(size(anomaly));
for j = 1:230
    ids = sub2ind([400 160],double(track.xloc{j}(:)),double(track.yloc{j}(:)));
    footprint(ids + (j-1)*400*160) = true;
    field = anomaly(:,:,j);
    values = field(ids);
    meanSST(j) = mean(values(isfinite(values)));
end
marks = [1 62 124 186 230];
ax = style.axes(1,2,1150,385,false,105);
axes(ax(1)); plot(1:230,dailySize,'LineWidth',2.3); grid on
for d = double(track.split_day(:)')-double(track.day(1))+1
    xline(d,'Color',[.8 .8 .8]);
end
ylabel('Grid cells'); style.panel(gca,1,'Event size');
axes(ax(2)); plot(1:230,meanSST,'Color',[.85 .325 .098],'LineWidth',2.3); grid on
ylabel('SST anomaly (°C)'); style.panel(gca,2,'Mean SST anomaly');
set(ax,'XTick',marks,'XTickLabel',cellstr(datestr(dates(marks),'dd mmm')),'XLim',[1 230]);
style.save(gcf,'07_tasman_history');

%% 4. Locate the event on four dates
chosen = [1 77 154 230];
ax = style.axes(2,2,1200,600,true);
colormap(style.balance);
for p = 1:4
    row = ceil(p/2); col = mod(p-1,2)+1;
    axes(ax(row,col)); j = chosen(p); z = anomaly(:,:,j)';
    imagesc(lon,lat,z,'AlphaData',isfinite(z)); axis xy; hold on
    set(gca,'Color',[.8 .8 .8]); caxis([-5 5]);
    contour(lon,lat,double(all(isnan(anomaly),3))',[.5 .5],'k');
    contour(lon,lat,double(footprint(:,:,j))',[.5 .5],'k','LineWidth',1.4);
    style.panel(gca,p,datestr(dates(j),'dd mmm yyyy'),90:20:170,-50:10:-30,row==1,col>1);
end
style.scale(ax,'SST anomaly (°C)');
style.save(gcf,'07_tasman_geographic');

%% 5. Normalize all 230 days with both boundary rules
[r,d0,s0,x,y] = spn(track,lon,lat,anomaly,0,1,100,'none');
[r1,d1,s1] = spn(track,lon,lat,anomaly,1,1,100,'none');
assert(r==r1 && isequal(size(d0{1}),[100 100 230]))
assert(isequal(size(s0),[100 100 5]))
daily = {d0{1},d1{1}}; stages = {s0,s1};
fprintf('R = %.2f km\n',r)

%% 6. Compare the moving disks on the same dates
ax = style.axes(2,4,1340,700,true);
colormap(style.thermal); labels = {'Event only','Full field'};
for row = 1:2
    for col = 1:4
        axes(ax(row,col));
        j = chosen(col); z = daily{row}(:,:,j); heading = datestr(dates(j),'dd mmm yyyy');
        theta = linspace(0,2*pi,180);
        fill(cos(theta),sin(theta),[.82 .82 .82],'EdgeColor','none'); hold on
        surf(x,y,ones(size(z)),z,'EdgeColor','none','FaceAlpha','flat',...
            'AlphaData',double(isfinite(z)),'AlphaDataMapping','none');
        view(2); axis equal; axis([-1.03 1.03 -1.03 1.03]); caxis([0 5]); grid off
        xticks(-1:1); yticks(-1:1);
        if row==2, xlabel('x / R'); else, xticklabels({}); end
        if col==1, ylabel([labels{row} '   y / R']); else, yticklabels({}); end
        style.panel(gca,4*(row-1)+col,heading);
    end
end
style.scale(ax,'SST anomaly (°C)');
style.save(gcf,'07_tasman_spatial_flags');

%% 7. Compare the five lifetime stages
for k = 1:2
    assert(isequaln(stages{k}(:,:,1),daily{k}(:,:,1)))
    assert(isequaln(stages{k}(:,:,5),daily{k}(:,:,end)))
    fprintf('%d zeros\n',nnz(stages{k}==0))
end
ax = style.axes(2,5,1480,635,true);
colormap(style.thermal); labels = {'Event only','Full field'};
for row = 1:2
    for col = 1:5
        axes(ax(row,col));
        z = stages{row}(:,:,col); heading = sprintf('t = %g',(col-1)/4);
        theta = linspace(0,2*pi,180);
        fill(cos(theta),sin(theta),[.82 .82 .82],'EdgeColor','none'); hold on
        surf(x,y,ones(size(z)),z,'EdgeColor','none','FaceAlpha','flat',...
            'AlphaData',double(isfinite(z)),'AlphaDataMapping','none');
        view(2); axis equal; axis([-1.03 1.03 -1.03 1.03]); caxis([0 5]); grid off
        xticks(-1:1); yticks(-1:1);
        if row==2, xlabel('x / R'); else, xticklabels({}); end
        if col==1, ylabel([labels{row} '   y / R']); else, yticklabels({}); end
        style.panel(gca,5*(row-1)+col,heading);
    end
end
style.scale(ax,'SST anomaly (°C)');
style.save(gcf,'07_tasman_normalized_time');

%% 8. Check the saved reference fields
for flag = 0:1
    file = fullfile(root,'validation','results',sprintf('matlab_tasman_spn_%d.mat',flag));
    if ~isfile(file), disp('Optional reference unavailable'); continue; end
    f = load(file);
    assert(abs(f.radius-r)<1e-8)
    assert(isequaln(f.snapshots{1},daily{flag+1}) && isequaln(f.normalized,stages{flag+1}))
    assert(isequal(f.xunit,x) && isequal(f.yunit,y))
end

%% 9. Reproduce the separate global smoothing example
a = load(fullfile(folder,'snaps.mat'));
b = load(fullfile(folder,'ocean_idx.mat'));
ocean = logical(b.ocean_idx);
binary = double(~isnan(a.snaps)); binary(~ocean) = NaN;
gx = 1.25:2.5:360; gy = -88.75:2.5:90;
near = grid_nearby_index(gx,gy,2.5);
fraction = convzz(binary,near,ocean);
smoothed = double(fraction>=0.5);
fields = {binary,fraction,smoothed};
titles = {'Raw presence','5° mean','Threshold ≥0.5'};
ax = style.axes(1,3,1350,335,true);
colormap([linspace(1,.25,256)' linspace(1,.41,256)' linspace(1,.88,256)']);
for j = 1:3
    axes(ax(j)); imagesc(gx,gy,fields{j}','AlphaData',ocean');
    axis xy; caxis([0 1]); set(gca,'Color',[.8 .8 .8]);
    style.panel(gca,j,titles{j},60:60:300,-60:30:60,false,j>1);
end
style.scale(ax,'Fraction');
style.save(gcf,'07_original_global_smoothing');

%% 10. Follow the event between snapshots
for name = {'event','norm0','norm1'}
    file = fullfile(root,'notebooks','animations',['07_tasman_' name{1} '.gif']);
    assert(numel(imfinfo(file))==230)
end
