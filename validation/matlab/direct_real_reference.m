function direct_real_reference(root)
% Compare both direct event definitions on the original 731-day mask.
addpath(root); setup_extremetracker();
folder=getenv('MHW_DATA_DIR');
if isempty(folder), folder=root; end
a=load(fullfile(folder,'mhw_ts.mat'));
mask=isfinite(a.mhw_ts) & a.mhw_ts>0;
clear a
results=cell(2,1);
for j=1:2
    conn=[6 26];
    [results{j},info]=track_mhw_3d_connected(mask,'Connectivity',conn(j));
    fprintf('Connectivity %d yielded %d events from %d components\n',conn(j),info.n_tracks,info.n_raw_components);
end
out=fullfile(root,'validation','results');
if ~isfolder(out), mkdir(out); end
save(fullfile(out,'direct_real.mat'),'results','-v7');
end
