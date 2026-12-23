function smoothing_reference(root,data_root)
s=load(fullfile(data_root,'snaps.mat')); o=load(fullfile(data_root,'ocean_idx.mat'));
lon=1.25:2.5:360; lat=-88.75:2.5:90; res=2.5;
binary=double(~isnan(s.snaps)); binary(~o.ocean_idx)=NaN;
near=grid_nearby_index(lon,lat,res);
fraction=convzz(binary,near,o.ocean_idx);
smoothed=double(fraction>=0.5);
save(fullfile(root,'validation','results','matlab_tasman_smoothing.mat'),'binary','fraction','smoothed','near','lon','lat','-v7');
fprintf('Original global 5-degree smoothing example finished.\n');
end
