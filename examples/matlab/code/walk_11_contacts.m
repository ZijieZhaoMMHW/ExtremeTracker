%% 1. Set up the session
root = setup_extremetracker();
style = walkthrough_style();

%% 2. Load the three seam tables
shared = load_seam_edges([],'sharedEdges');
corners = load_seam_edges([],'cornerEdges');
pairs = load_seam_edges();
assert(isequal(sortrows(sort([shared;corners],2)),sortrows(sort(pairs,2))))
disp([size(shared,1) size(corners,1) size(pairs,1)])

%% 3. Track one diagonal step
pair = corners(1,:);
[i,j,tile] = ind2sub([90 90 13],pair(:)); disp([i j tile])
mask = false(90,90,13,2,2);
mask([pair(1) pair(2)+3*90*90*13]) = true;
args = {'MinDuration',1,'Verbose',false};
apart = track_mhw_4d_llc(mask,shared,args{:});
joined = track_mhw_4d_llc(mask,pairs,args{:});
assert(numel(apart)==2 && numel(joined)==1)
assert(isequal(sort(double(vertcat(joined.idx5{:}))),find(mask)))

%% 4. Count contacts for each tile pair
ax = style.axes(1,2,1070,545,true);
colormap(style.viridis);
names = {'Shared edge','Vertex only'}; tables = {shared,corners};
for k = 1:2
    tiles = ceil(tables{k}/8100);
    h = accumarray(tiles,1,[13 13]); counts = h+h';
    assert(sum(sum(triu(counts,1)))==size(tables{k},1))
    axes(ax(k)); imagesc(counts); axis xy; caxis([0 320]);
    xlabel('Tile'); xticks(1:13); yticks(1:13);
    if k==1, ylabel('Tile'); else, yticklabels({}); end
    style.panel(gca,k,names{k});
end
style.scale(ax,'Pairs');
style.save(gcf,'11_corner_contacts');
