%% 1. Set up the session
root = setup_extremetracker();
style = walkthrough_style();

%% 2. Read the native coordinates and seam table
gridData = load(fullfile(root,'test','fixtures','llc90_topology.mat'));
XC = double(gridData.XC); YC = double(gridData.YC);
edges = load_seam_edges();
assert(isequal(size(edges),[6910 2]))
tile = ceil(edges/8100);
disp(size(edges))

%% 3. Locate the tiles and count their contacts
h = accumarray(tile,1,[13 13]); counts = h+h';
ax = style.axes(1,2,1280,560,true,100);
colormap(style.viridis);
axes(ax(1)); ids = 1:12:numel(XC);
scatter(XC(ids),YC(ids),9,ceil(ids/8100),'filled');
colormap(ax(1),style.colors(1:13,:)); caxis([.5 13.5]); axis([-180 180 -90 90]);
b = colorbar('southoutside'); b.Ticks = 1:13; b.Label.String = 'Tile ID';
style.panel(gca,1,'LLC90 grid',-120:60:120,-60:30:60);
axes(ax(2)); imagesc(counts'); axis xy; xticks(1:2:13); yticks(1:2:13);
xlabel('Tile B'); ylabel('Tile A'); style.panel(gca,2,'Seam pairs');
style.scale(ax(2),'Pair count');
style.save(gcf,'04_llc_geography_and_topology');

%% 4. Inspect the orientation of one seam
[~,loc] = max(counts(:)); [ta,tb] = ind2sub([13 13],loc);
rows = find((tile(:,1)==ta & tile(:,2)==tb) | (tile(:,1)==tb & tile(:,2)==ta));
ends = edges(rows,:); flipRows = tile(rows,1)~=ta;
ends(flipRows,:) = ends(flipRows,[2 1]);
tiles = [ta tb]; ax = style.axes(1,2,990,505,true);
colormap(style.viridis);
for k = 1:2
    [ii,jj] = ind2sub([90 90],mod(ends(:,k)-1,8100)+1);
    axes(ax(k)); scatter(ii,jj,34,1:numel(rows),'filled'); hold on
    scatter(ii(1),jj(1),125,[.86 .08 .24],'d','filled');
    axis([-2 93 -2 93]); xlabel('i index');
    if k==1, ylabel('j index'); else, yticklabels({}); end
    style.panel(gca,k,sprintf('Tile %d',tiles(k)));
end
style.scale(ax,'Pair order');
style.save(gcf,'04_llc_orientation');

%% 5. Track four depth and time offsets
pair = edges(rows(1),:); nh = 90*90*13;
cases = [1 1 1 1;1 2 1 2;1 3 1 1;1 1 1 3];
names = {'Same day, layer','Diagonal','Depth gap','Time gap'};
expected = [1 1 2 2]; colors = [.25 .41 .88;1 .55 0];
ax = style.axes(1,4,1220,365);
for k = 1:4
    z = cases(k,1:2); d = cases(k,3:4);
    ids = pair + nh*(z-1+3*(d-1));
    mask = false(90,90,13,3,3); mask(ids) = true;
    tr = track_mhw_4d_llc(mask,edges,'MinDuration',1,'Verbose',false);
    assert(numel(tr)==expected(k))
    parts = arrayfun(@(t) vertcat(t.idx5{:}),tr,'UniformOutput',false);
    assert(isequal(sort(double(vertcat(parts{:}))),sort(ids(:))))
    axes(ax(k)); scatter(d,z,185,colors([1 numel(tr)],:),'filled');
    axis([.5 3.5 .5 3.75]); xticks(1:3); yticks(1:3);
    if k==1
        text(1,1.36,'A + B','HorizontalAlignment','center','FontSize',15);
    else
        text(d,z+.36,{'A','B'},'HorizontalAlignment','center','FontSize',15);
    end
    xlabel('Local day'); if k==1, ylabel('Depth index'); else, yticklabels({}); end
    style.panel(gca,k,names{k});
end
style.save(gcf,'04_llc_seam_cases');

%% 6. Test all 6,910 seam pairs
f = load(fullfile(root,'test','fixtures','boundaries.mat'));
for k = 1:size(f.offsets,1)
    dz = f.offsets(k,1); dt = f.offsets(k,2);
    join = max(abs([dz dt]))<=1;
    for b = 1:max(f.batches)
        p = edges(f.batches==b,:);
        a = p(:,1)+nh*(max(0,-dz)+3*max(0,-dt));
        c = p(:,2)+nh*(max(0,dz)+3*max(0,dt));
        mask = false(90,90,13,3,3); mask([a;c]) = true;
        tr = track_mhw_4d_llc(mask,edges,'MinDuration',1,'Verbose',false);
        assert(numel(tr)==f.llc_count(k,b))
        parts = arrayfun(@(t) sort(double(vertcat(t.idx5{:})))',tr,'UniformOutput',false);
        if join, expected = sort([a c],2); else, expected = [a;c]; end
        assert(isequal(sortrows(vertcat(parts{:})),sortrows(expected)))
    end
end
disp(size(f.offsets,1)*size(edges,1))

%% 7. Check the small reference grids
f = load(fullfile(root,'test','fixtures','llc4d.mat'));
for k = 1:numel(f.masks)
    tr = track_mhw_4d_llc(f.masks{k},f.seamEdges,'MinDuration',1,'Verbose',false);
    assert(isequaln(tr,f.tracks{k}))
end
