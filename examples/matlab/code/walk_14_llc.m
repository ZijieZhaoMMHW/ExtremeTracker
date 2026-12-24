%% 1. Set up the session
root = setup_extremetracker();
style = walkthrough_style();

%% 2. Read the occupied cells
f = load(fullfile(root,'data','cases','llc.mat'));
dims = double(f.dims); idx = double(f.indices(:));
mask = false(dims); mask(idx) = true;
assert(issorted(idx) && nnz(mask)==numel(idx))
lon = f.lon(:); lat = f.lat(:); depth = f.depth(:);
dates = datenum(f.start,'yyyy-mm-dd')+(0:dims(end)-1);
disp([dims nnz(mask)])

%% 3. Track the combined mask
[tracks,info] = track_mhw_4d_llc(mask,load_seam_edges(),'Verbose',false);
before = info.n_tile_components;
assert(isequal([before numel(tracks) nnz(mask)],[5 4 3057]))
disp([before numel(tracks)])

%% 4. Recover the label, layer and date of every occupied cell
predicted = zeros(size(idx));
for k = 1:numel(tracks)
    ids = double(vertcat(tracks(k).idx5{:}));
    [found,loc] = ismember(ids,idx);
    assert(all(found) && ~any(predicted(loc)))
    predicted(loc) = k;
end
assert(all(predicted>0))
[localI,localJ,tile,z,day] = ind2sub(dims,idx);

%% 5. Map the tracks and their vertical extent
x = lon;
markers = {'o','s','^','d'};
ax = style.axes(1,2,1170,510,false,132);
for k = 1:numel(tracks)
    ids = find(predicted==k);
    axes(ax(1)); hold on
    handles(k) = scatter(x(ids),lat(ids),68,style.colors(k,:),markers{k},'filled');
    names{k} = sprintf('Event %d (%d d)',k,numel(tracks(k).day));
    axes(ax(2)); hold on
    scatter(day(ids),depth(z(ids)),70,style.colors(k,:),markers{k},'filled');
end
axes(ax(1));
style.panel(gca,1,'Event footprints',-38:3:-26,26:3:41);
axes(ax(2)); set(gca,'YDir','reverse'); grid on
marks = round(linspace(1,numel(dates),5));
xticks(marks); xticklabels(datestr(dates(marks),'dd mmm'));
xlabel('Date in 1995'); ylabel('Layer center depth (m)');
style.panel(gca,2,'Vertical extent');
legend(ax(1),handles,names,'Location','southoutside','NumColumns',2,'FontSize',13);
style.save(gcf,'14_llc_volumes');

%% 6. Count the largest event on each side
[~,k] = max(arrayfun(@(tr) sum(tr.nvoxels),tracks));
keep = predicted==k; days = double(tracks(k).day(:));
side = tile;
sides = unique(side(keep)); names = compose('Tile %d',sides);
counts = zeros(numel(days),2);
for j = 1:numel(days)
    for u = 1:2
        counts(j,u) = nnz(keep & day==days(j) & side==sides(u));
    end
end
assert(isequal(sum(counts,2),double(tracks(k).nvoxels(:))))
both = find(all(counts>0,2)); [~,b] = max(sum(counts(both,:),2));
slots = [1 max(2,min(both(b),numel(days)-1)) numel(days)];
colors = [0 .447 .741;.85 .325 .098];
ax = style.axes(2,3,1150,675);
for p = 1:3
    axes(ax(1,p)); hold on; d = days(slots(p));
    for u = 1:2
        q = keep & day==d & side==sides(u);
        scatter(x(q),lat(q),80,colors(u,:),'filled');
    end
    xlim([min(x(keep))-.8 max(x(keep))+.8]);
    ylim([min(lat(keep))-.45 max(lat(keep))+.45]);
    style.panel(gca,p,datestr(dates(d),'dd mmm yyyy'),-38:4:-26,26:2:34,false,p>1);
end
pos = ax(2,1).Position; pos(3) = sum(ax(2,3).Position([1 3]))-pos(1);
delete(ax(2,2:3)); axes(ax(2,1)); set(gca,'Position',pos);
bars = bar(counts,'grouped');
for u = 1:2, bars(u).FaceColor = colors(u,:); end
marks = round(linspace(1,numel(days),5));
xticks(marks); xticklabels(datestr(dates(days(marks)),'dd mmm'));
ylabel('Voxels'); set(gca,'YGrid','on');
legend(names,'Location','southoutside','Orientation','horizontal','FontSize',14);
style.panel(gca,4,'Daily voxel count');
style.save(gcf,'14_llc_history');

%% 7. Withhold the seam table
isolated = track_mhw_4d_llc(mask,zeros(0,2),'MinDuration',1,'Verbose',false);
assert(numel(isolated)==5)
parts = arrayfun(@(tr) vertcat(tr.idx5{:}),isolated,'UniformOutput',false);
assert(isequal(sort(double(vertcat(parts{:}))),idx))
perTile = accumarray([predicted tile],1,[numel(tracks) 13]);
assert(isequal(perTile(k,[3 11]),[2777 30]))
disp(perTile(k,[3 11]))

%% 8. Find an occupied seam pair
edges = load_seam_edges(); h = mod(idx-1,prod(dims(1:3)))+1;
pair = [];
for u = 1:numel(idx)
    adjacent = [edges(edges(:,1)==h(u),2);edges(edges(:,2)==h(u),1)];
    if isempty(adjacent), continue; end
    v = find(ismember(h,adjacent) & abs(z-z(u))<=1 & abs(day-day(u))<=1,1);
    if ~isempty(v), pair = [u v]; break; end
end
assert(numel(pair)==2 && predicted(pair(1))==predicted(pair(2)))
for q = pair
    fprintf('(%d,%d,%d)  %.1f m  %s\n',localI(q),localJ(q),tile(q),depth(z(q)),datestr(dates(day(q)),29))
end

%% 9. Compare with the archive
member = double(f.member(:));
assert(numel(unique(member))==numel(tracks))
for k = 1:numel(tracks)
    group = unique(member(predicted==k));
    assert(isscalar(group) && isequal(idx(member==group),idx(predicted==k)))
end
ref = load(fullfile(root,'test','fixtures','case_llc.mat'));
assert(isequaln(tracks,ref.tracks))
