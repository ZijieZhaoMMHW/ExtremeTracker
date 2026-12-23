function out = example_volume(grid,show_plot)
% Recover independent archived events from their combined unlabeled mask.
% example_volume('dateline') and example_volume('llc') use different grids.
if nargin<1, grid='dateline'; end
if nargin<2, show_plot=true; end
assert(ismember(grid,{'dateline','llc'}));
s=load(fullfile(fileparts(mfilename('fullpath')),'..','data','cases',[grid '.mat']));
dims=double(s.dims); idx=double(s.indices(:)); mask=false(dims); mask(idx)=true;
assert(nnz(mask)==numel(idx));
if strcmp(grid,'llc')
    [tracks,info]=track_mhw_4d_llc(mask,'Verbose',false);
    key='idx5'; before=info.n_tile_components;
else
    [tracks,info]=track_mhw_4d_lonlat(mask,'Verbose',false);
    key='idx4'; before=info.n_components_before_periodic_union;
end
% Only now read the saved memberships. Track IDs can be permuted.
member=double(s.member(:)); predicted=zeros(size(idx));
assert(numel(tracks)==numel(unique(member)));
for k=1:numel(tracks)
    lists=tracks(k).(key); ids=double(vertcat(lists{:}));
    [present,loc]=ismember(ids,idx);
    assert(all(present) && ~any(predicted(loc)));
    group=unique(member(loc));
    assert(isscalar(group) && isequal(sort(ids),idx(member==group)));
    predicted(loc)=k;
end
assert(all(predicted>0) && before>numel(tracks));
fprintf('%s, %d cells through time, %d components before joining, %d after\n',...
    grid,numel(idx),before,numel(tracks));
out=struct('tracks',tracks,'info',info,'predicted',predicted);
if show_plot
    x=s.lon(:); periodic=strcmp(grid,'dateline');
    if periodic, x=mod(x,360); end
    [~,z,t]=ind2sub([prod(dims(1:end-2)) dims(end-1:end)],idx);
    ax=example_axes(1,2,1120,465,false,100);
    axes(ax(1)); scatter(x,s.lat(:),35,predicted,'filled'); caxis([.5 numel(tracks)+.5]);
    if periodic
        xline(180,'k--','LineWidth',1.4);
        example_panel(gca,1,'Event footprints',171:3:183,-74:3:-59);
    else
        example_panel(gca,1,'Event footprints',-38:3:-26,26:3:41);
    end
    axes(ax(2)); scatter(t,s.depth(z),35,predicted,'filled'); set(gca,'YDir','reverse');
    xlabel(['Day 1 = ' s.start]); ylabel('Depth (m)'); set(gca,'XGrid','on','YGrid','on');
    example_panel(gca,2,'Vertical extent');
    colormap(lines(numel(tracks))); caxis([.5 numel(tracks)+.5]);
end
end
