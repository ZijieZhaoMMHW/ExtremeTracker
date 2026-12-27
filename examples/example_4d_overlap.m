function [direct,all_sizes,filtered,info] = example_4d_overlap()
% Replay the Southern Ocean field on its original periodic grid.
root=fileparts(fileparts(mfilename('fullpath')));
f=load(fullfile(root,'data','cases','dateline.mat'));
idx=double(f.indices(:));
mask=false(double(f.dims(:)'));
mask(idx)=true;
% The input contains only three selected tracks. No smoothing is applied.
direct=track_mhw_4d_lonlat(mask);
[all_sizes,info]=track_mhw_4d_overlap(mask,'PeriodicLon',true,'MinVoxels',1);
filtered=track_mhw_4d_overlap(mask,'PeriodicLon',true);
groups=arrayfun(@(tr) vertcat(tr.idx4{:}),all_sizes,'UniformOutput',false);
assert(isequal(sort(double(vertcat(groups{:}))),idx));
assert(isequal(info.daily(:,1),info.daily(:,2)));
names={'Direct','Overlap, 1+','Overlap, 125+'};
sets={direct,all_sizes,filtered};
for j=1:numel(sets)
    sizes=sort(arrayfun(@(tr) sum(double(tr.nvoxels)),sets{j}));
    fprintf('%s  %d track(s), %d records, sizes %s\n',names{j},numel(sizes),sum(sizes),mat2str(sizes(:)'));
end
end
