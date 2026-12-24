%% 1. Set up the session
root = setup_extremetracker();
style = walkthrough_style();

%% 2. Read the synthetic track and field
f = load(fullfile(root,'test','fixtures','spn_options.mat'));
tracks = f.tr; lon = f.lon; lat = f.lat; data = f.data;

%% 3. Change the source region and keep the sampling radius fixed
[r0,~,plain,x0,y0] = spn(tracks,lon,lat,data,1,1.2,27,'none',0);
[r,daily,wide,x,y] = spn(tracks,lon,lat,data,1,1.2,27,'none',225);
assert(r==r0 && isequal(x,x0) && isequal(y,y0))
assert(isequaln(wide,f.normalized))
assert(isequaln(wide(:,:,1),daily{1}(:,:,1)) && isequaln(wide(:,:,5),daily{1}(:,:,end)))
disp([nnz(isfinite(plain)) nnz(isfinite(wide))])

%% 4. Compare the start, midpoint and end
ax = style.axes(2,3,1070,750,true);
fields = {plain,wide}; buffer = [0 225]; colormap(style.balance);
for row = 1:2
    for col = 1:3
        z = fields{row}(:,:,2*col-1); ok = isfinite(z);
        axes(ax(row,col)); scatter(x(ok),y(ok),24,z(ok),'filled');
        axis equal; axis([-1.05 1.05 -1.05 1.05]); caxis([-1 1]);
        xticks(-1:1); yticks(-1:1);
        if row==2, xlabel('x / disk radius'); else, xticklabels({}); end
        if col==1, ylabel('y / disk radius'); else, yticklabels({}); end
        style.panel(gca,3*(row-1)+col,sprintf('%d km, t = %g',buffer(row),(col-1)/2));
    end
end
style.scale(ax,'Field value');
style.save(gcf,'10_spn_dateline');
