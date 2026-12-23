function tracks = example_replay(grid,show_plot)
% Restore occupied archived voxels on the original horizontal grid.
if nargin<2, show_plot=true; end
root=fileparts(fileparts(mfilename('fullpath')));
f=load(fullfile(root,'test','fixtures',['event_' grid '.mat']));
dims=double(f.dims); mask=false(dims); mask(f.indices)=true;
if strcmp(grid,'llc')
    tracks=track_mhw_4d_llc(mask);
    ids=vertcat(tracks.idx5{:});
else
    tracks=track_mhw_4d_lonlat(mask);
    ids=vertcat(tracks.idx4{:});
end
assert(numel(tracks)==1 && isequal(sort(double(ids(:))),double(f.indices(:))));
if show_plot
    depth_time=reshape(sum(reshape(mask,[],dims(end-1),dims(end)),1),dims(end-1:end));
    imagesc(double(f.first_day)+(0:dims(end)-1),double(f.first_depth)+(0:dims(end-1)-1),depth_time);
    xlabel('Archive day'); ylabel('Archive depth index'); colorbar
    title(sprintf('%s event %d | occupied horizontal cells',grid,f.track_id));
end
end
