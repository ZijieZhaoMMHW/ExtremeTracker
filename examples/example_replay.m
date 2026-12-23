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
    ax=example_axes(1,1,850,450,true);
    imagesc(double(f.first_day)+(0:dims(end)-1),double(f.first_depth)+(0:dims(end-1)-1),depth_time);
    yticks(double(f.first_depth)+(0:dims(end-1)-1));
    xlabel('Archive day'); ylabel('Depth index');
    example_scale(ax,'Occupied cells');
    example_panel(ax,0,sprintf('%s event %d',upper(grid),f.track_id));
end
end
