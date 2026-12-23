%% 1. Set up the session
root = setup_extremetracker();
style = walkthrough_style();

%% 2. Read the coastal snapshot
f = load(fullfile(root,'data','cases','atlantic.mat'));
lon = f.lon; lat = f.lat;
wet = logical(f.wet); raw = double(f.raw); raw(~wet) = NaN;
disp(size(raw))

%% 3. Calculate the two fractions
window = grid_nearby_index(lon,lat,1.5);
box = convzz(raw,window,wet);
[near,neighbors] = knn_smooth(raw,lon,lat,wet,49);
assert(isequaln(near,convzz(raw,neighbors,wet)))
ix = 4:numel(lon)-3; iy = 4:numel(lat)-3;
assert(isequaln(box(ix,iy),f.window_reference(ix,iy)))
changed = (box>=0.5)~=(near>=0.5);
disp([nnz(wet(ix,iy)) nnz(changed(ix,iy))])

%% 4. Map the interior
fields = {raw,box,near}; names = {'MHW mask','3° window','49 nearest neighbors'};
ax = style.axes(1,3,1240,405,true);
colormap(style.viridis);
for j = 1:3
    axes(ax(j)); z = fields{j}(ix,iy)';
    imagesc(lon(ix)-360,lat(iy),z,'AlphaData',isfinite(z)); axis xy; caxis([0 1]);
    set(gca,'Color',[.75 .75 .75]); hold on
    contour(lon(ix)-360,lat(iy),double(wet(ix,iy))',[.5 .5],'k','LineWidth',1.1);
    style.panel(gca,j,names{j},-70:5:-55,30:5:45,false,j>1);
end
style.scale(ax,'Active fraction');
style.save(gcf,'13_atlantic_fractions');

%% 5. Inspect the largest change across the threshold
[i,j] = find(changed(ix,iy));
ids = sub2ind(size(wet),i+3,j+3);
[~,k] = max(abs(near(ids)-box(ids)));
p = ids(k); [i,j] = ind2sub(size(wet),p);
ax = style.axes(1,2,1020,480); names = {'Window','Spherical KNN'};
colormap(style.viridis);
lists = {window{p},neighbors{p}};
for k = 1:2
    q = lists{k}; q = q(wet(q));
    [x,y] = ind2sub(size(wet),q);
    axes(ax(k)); scatter(lon(x)-360,lat(y),135,raw(q),'filled'); hold on
    colormap([30 119 146;208 93 47]/255); caxis([0 1]);
    plot(lon(i)-360,lat(j),'kx','LineWidth',2,'MarkerSize',15); grid on
    xlim(lon(i)-360+[-4.2 4.2]); ylim(lat(j)+[-3.5 3.5]);
    label = sprintf('%s (%d/%d active)',names{k},nnz(raw(q)),numel(q));
    style.panel(gca,k,label,-78:2:-70,38:2:44,false,k>1);
end
style.save(gcf,'13_neighbor_decision');

%% 6. Verify the neighbor lists
ref = load(fullfile(root,'test','fixtures','case_atlantic.mat'));
assert(isequal(neighbors,ref.neighbors) && isequaln(box,ref.box))
assert(isequaln(near,ref.near) && isequal(changed,ref.changed))
