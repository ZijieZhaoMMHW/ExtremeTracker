function out=example_4d_overlap_llc()
% Compare daily volume overlap on native LLC90 with and without seam contacts.
root=fileparts(fileparts(mfilename('fullpath')));
f=load(fullfile(root,'data','cases','llc.mat'));
dims=double(f.dims(:)');
idx=double(f.indices(:));
mask=false(dims);
mask(idx)=true;
edges=load_seam_edges();
[joined,info]=track_mhw_4d_overlap_llc(mask,edges,'MinVoxels',1);
isolated=track_mhw_4d_overlap_llc(mask,zeros(0,2),'MinVoxels',1);
screened=track_mhw_4d_overlap_llc(mask,edges);
for group={joined,isolated}
    parts=arrayfun(@(tr) double(vertcat(tr.idx5{:})),group{1},'UniformOutput',false);
    assert(isequal(sort(vertcat(parts{:})),idx));
end
% Derive tile membership from the native indices, without archived labels.
tile=@(tr) unique(mod(floor((double(vertcat(tr.idx5{:}))-1)/prod(dims(1:2))),dims(3))+1);
crossing=joined(arrayfun(@(tr) numel(tile(tr))>1,joined));
assert(isscalar(crossing) && isequal(tile(crossing),[3;11]) && sum(crossing.nvoxels)==1050);
assert(numel(joined)==7 && numel(isolated)==8);
fprintf('With seams: %d tracks. Without seams: %d tracks.\n',numel(joined),numel(isolated));
fprintf('Tiles 3 and 11: %d records on days %d to %d.\n',sum(crossing.nvoxels),crossing.day(1),crossing.day(end));
fprintf('Default size filter: %d track, %d records.\n',numel(screened),sum(screened.nvoxels));
out=struct('joined',joined,'isolated',isolated,'screened',screened,'crossing',crossing,'info',info);
end
