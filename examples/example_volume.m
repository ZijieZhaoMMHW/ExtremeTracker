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
    x=s.lon(:); if strcmp(grid,'dateline'), x=mod(x,360); end
    [~,z,t]=ind2sub([prod(dims(1:end-2)) dims(end-1:end)],idx);
    figure('Color','w','Position',[80 120 1100 430]);
    subplot(1,2,1); scatter(x,s.lat(:),12,predicted,'filled');
    xlabel('Longitude (degrees east)'); ylabel('Latitude (degrees north)'); title('Occupied centers');
    subplot(1,2,2); scatter(t,s.depth(z),14,predicted,'filled'); set(gca,'YDir','reverse');
    xlabel(['Day from ' s.start ' (day 1)']); ylabel('Depth (m)'); title('Occupied layers by event');
    colormap(lines(numel(tracks))); caxis([.5 numel(tracks)+.5]);
end
end
