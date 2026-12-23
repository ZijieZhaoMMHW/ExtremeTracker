function event_reference(root)
% Replay the occupied cells of two archived tracks with the public APIs.
addpath(root); setup_extremetracker();
folder=fullfile(root,'test','fixtures');
for name={'lonlat','llc'}
    f=load(fullfile(folder,['event_' name{1} '.mat']));
    mask=false(double(f.dims)); mask(f.indices)=true;
    if strcmp(name{1},'llc')
        [tracks,info]=track_mhw_4d_llc(mask,'Verbose',false);
        field='idx5';
    else
        [tracks,info]=track_mhw_4d_lonlat(mask,'Verbose',false);
        field='idx4';
    end
    assert(numel(tracks)==1 && isequal(sort(double(vertcat(tracks.(field){:}))),double(f.indices(:))));
    fprintf('%s track %d recovered %d voxels over %d days.\n',name{1},f.track_id,nnz(mask),numel(tracks.day));
    save(fullfile(folder,['replay_' name{1} '.mat']),'tracks','info','-v7');
end
end
