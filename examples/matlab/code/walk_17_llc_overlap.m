%% 1. Set up the session
root = setup_extremetracker();
style = walkthrough_style();

%% 2. Read the occupied cells
f = load(fullfile(root,'data','cases','llc.mat'));
dims = double(f.dims(:)'); idx = double(f.indices(:));
mask = false(dims); mask(idx) = true;
assert(issorted(idx) && nnz(mask)==numel(idx) && numel(idx)==3057)
[~,~,tile,z,day] = ind2sub(dims,idx);
x = double(f.lon(:));
y = double(f.lat(:)); depth = double(f.depth(:));
dates = datenum(f.start,'yyyy-mm-dd')+(0:dims(end)-1);
disp([dims nnz(mask)])

%% 3. Compare two tracking rules
edges = load_seam_edges();
direct = track_mhw_4d_llc(mask,edges,'Verbose',false);
[tracks,info] = track_mhw_4d_overlap_llc(mask,edges,'MinVoxels',1);
filtered = track_mhw_4d_overlap_llc(mask,edges);
assert(isequal([numel(direct) numel(tracks) numel(filtered)],[4 7 1]))
assert(sum(filtered.nvoxels)==2131 && isequal(info.daily(:,1),info.daily(:,2)))
for group = {direct,tracks,filtered}
    n = sum(arrayfun(@(t) sum(double(t.nvoxels)),group{1}));
    fprintf('Tracks = %d, voxel-days = %d\n',numel(group{1}),n);
end

%% 4. Identify the tracks inside the largest connected event
owner = zeros(numel(idx),2); groups = {direct,tracks};
for col = 1:2
    group = groups{col};
    for k = 1:numel(group)
        ids = double(vertcat(group(k).idx5{:}));
        [found,pos] = ismember(ids,idx);
        assert(all(found) && numel(unique(pos))==numel(pos) && ~any(owner(pos,col)))
        owner(pos,col) = k;
    end
end
assert(all(owner(:)>0))
[~,big] = max(arrayfun(@(t) sum(double(t.nvoxels)),direct));
inside = owner(:,1)==big;
order = unique(owner(inside,2));
[sizes,perm] = sort(arrayfun(@(t) sum(double(t.nvoxels)),tracks(order)),'descend');
order = order(perm);
[~,ranked] = ismember(owner(:,2),order);
assert(isequal(ranked>0,inside) && nnz(inside)==2807)
assert(isequal(sizes(:)',[1437,1050,320]))
disp(sizes(:)')

%% 5. Map the same depth on the same day
shown = inside & day==12 & z==4;
assert(nnz(shown)==68 && isequal(unique(ranked(shown)),[1;2]))
assert(strcmp(datestr(dates(12),'yyyy-mm-dd'),'1995-03-13'))
ax = style.axes(1,2,1180,515);
titles = {'Direct connectivity','Daily overlap'};
for col = 1:2
    axes(ax(col)); hold on
    xlim([-39.6,-27.3]); ylim([25.4,34.6]); xline(-38,'k--','LineWidth',1.6);
    colors = style.colors(3,:);
    if col==2, colors = style.colors(ranked(shown),:); end
    scatter(x(shown),y(shown),212,colors,'o','filled');
    style.panel(gca,col,titles{col},-38:2:-28,26:2:34,false,col==2);
end
style.save(gcf,'17_llc_maps');

%% 6. Disable the seams and trace the crossing
crossing = ranked==2;
assert(isequal(unique(tile(crossing)),[3;11]) && nnz(crossing & tile==11)==30)
isolated = track_mhw_4d_overlap_llc(mask,zeros(0,2),'MinVoxels',1);
groups = arrayfun(@(t) double(vertcat(t.idx5{:})),isolated,'UniformOutput',false);
assert(numel(groups)==8 && isequal(sort(vertcat(groups{:})),idx))
shared = cellfun(@(g) numel(intersect(idx(crossing),g)),groups);
assert(isequal(sort(shared(shared>0)),[30;1020]))
disp(sort(cellfun(@numel,groups(:)))')

%% 7. Follow the tracks through March
days = 1:numel(dates);
counts = zeros(numel(days),3); west = zeros(numel(days),1);
for d = days
    for r = 1:3, counts(d,r) = nnz(day==d & ranked==r); end
    west(d) = nnz(day==d & crossing & tile==11);
end
assert(isequal(sum(counts,1),sizes(:)'))
assert(sum(west)==30 && max(west)==4 && isequal(find(west)',6:16))
ax = style.axes(1,2,1180,480,false,54);
marks = round(linspace(1,numel(days),5));
axes(ax(1)); hold on
palette = style.colors([1 2 5],:);
for r = 1:3, plot(days,counts(:,r),'Color',palette(r,:),'LineWidth',3); end
legend({'Track 1','Track 2','Track 3'},'Location','northeast','FontSize',12);
ylabel('Voxels'); axis([0 26 0 100]);
style.panel(gca,1,'Daily track sizes');
axes(ax(2)); bar(days,west,'FaceColor',style.colors(2,:),'EdgeColor','none');
axis([0 26 0 4.5]); yticks(0:4);
style.panel(gca,2,'Track 2 on tile 11');
set(ax,'XTick',marks,'XTickLabel',datestr(dates(marks),'dd mmm'),'YGrid','on');
style.save(gcf,'17_llc_history');
