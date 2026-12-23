%% 1. Set up the session
root = setup_extremetracker();
style = walkthrough_style();

%% 2. Read the supplied track and regional temperature field
f = load(fullfile(root,'data','cases','australia_2013.mat'));
lon = f.lon_used; lat = f.lat_used;
area = f.area_used; anomaly = f.data_anom; tr = f.tracks;
dates = datenum(1982,1,1)+double(tr.day(:))-1;
assert(dates(1)==datenum(2013,1,4) && dates(end)==datenum(2013,1,16))

%% 3. Rebuild the daily footprints and find the peak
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

%% 4. Plot the daily area and integrated anomaly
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

%% 5. Normalize the surrounding field
[r,snapshots,stages,x,y] = spn(tr,lon,lat,anomaly,1,2,50,'none',223);
daily = snapshots{1};
assert(isequaln(stages,daily(:,:,1:3:end)))
fprintf('R = %.2f km\n',r)

%% 6. Compare onset, peak and end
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

%% 7. Check the timing and sampled fields
ref = load(fullfile(root,'test','fixtures','case_australia.mat'));
assert(isequaln(replay,ref.replay) && abs(r-ref.r)<1e-8)
assert(isequaln(stages(:,:,2),daily(:,:,peak)))
assert(isequaln(daily,ref.daily) && isequaln(stages,ref.stages))
