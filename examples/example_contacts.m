function out = example_contacts(show_plot)
% Isolate an LLC90 cell pair that shares only a vertex across tiles.
if nargin<1, show_plot=true; end
edges=load_seam_edges([],'sharedEdges');
corners=load_seam_edges([],'cornerEdges');
full=load_seam_edges();
pair=corners(1,:);
mask=false(90,90,13,2,2);
ids=[pair(1);pair(2)+3*90*90*13]; % Layer 1, day 1 and layer 2, day 2.
mask(ids)=true;
args={'MinDuration',1,'Verbose',false};
apart=track_mhw_4d_llc(mask,edges,args{:});
joined=track_mhw_4d_llc(mask,full,args{:});
assert(numel(apart)==2 && numel(joined)==1);
assert(isequal(sort(double(vertcat(joined.idx5{:}))),sort(ids)));
counts=zeros(13,13,2);
tables={edges,corners};
for k=1:2
    tiles=ceil(tables{k}/(90*90));
    h=accumarray(tiles,1,[13 13]);
    counts(:,:,k)=h+h';
end
out=struct('pair',pair,'counts',counts,'edgeOnly',apart,'full',joined);
if show_plot
    ax=example_axes(1,2,1070,545,true);
    names={'Shared edge','Vertex only'};
    for k=1:2
        axes(ax(k)); imagesc(counts(:,:,k)); axis xy; caxis([0 max(counts(:))]);
        xlabel('Tile'); xticks(1:13); yticks(1:13);
        if k==1, ylabel('Tile'); else, yticklabels({}); end
        example_panel(gca,k,names{k});
    end
    example_scale(ax,'Cell pairs');
end
end
