function test_overlap_4d()
% Check unfiltered ownership and daily object screening against Sun et al.
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); setup_extremetracker();
a=false(24,12,7,7);
a(3:7,4:8,2:6,:)=true;
a(13:20,4:8,2:6,:)=true;
a(8:12,4:8,2:6,4)=true;
[tr,info]=track_mhw_4d_overlap(a);
assert(numel(tr)==2);
assert(isequal(double(tr(1).nvoxels(:))',[125 125 125 200 125 125 125]));
assert(isequal(double(tr(2).nvoxels(:))',[200 200 200 250 200 200 200]));
assert(isequal(info.daily(4,:),[450 450 2 0 1]));
assert(isempty(track_mhw_4d_overlap(a,'MinDuration',8)));
b=false(7,2,1,5);
b(1:2,1,1,1)=true;
b(2:3,1,1,[2 4 5])=true;
assert(numel(track_mhw_4d_overlap(b,'MinVoxels',1,'MinDuration',1))==2);
assert(numel(track_mhw_4d_overlap(b,'MinVoxels',1,'MinDuration',1,'OverlapRatio',0.51))==3);
c=false(8,4,3,2);
c(1,2,1,1)=true; c(8,3,2,1)=true; c(2,2,1,2)=true;
assert(numel(track_mhw_4d_overlap(c,'MinVoxels',1,'MinDuration',1))==3);
assert(numel(track_mhw_4d_overlap(c,'MinVoxels',1,'MinDuration',1,'PeriodicLon',true))==2);
f=load(fullfile(root,'data','cases','dateline.mat'));
idx=double(f.indices(:));
mask=false(double(f.dims(:)'));
mask(idx)=true;
ref=load(fullfile(root,'test','fixtures','sun_overlap_4d.mat'));
for cut=[1 125]
    [tr,info]=track_mhw_4d_overlap(mask,'MinVoxels',cut,'PeriodicLon',true,'MinDuration',1);
    group=ref.(sprintf('case%d',cut));
    assert(numel(tr)==max(group));
    assert(sum(info.daily(:,2))==nnz(group));
    seen=false(numel(tr),1);
    for i=1:numel(tr)
        members=sort(double(vertcat(tr(i).idx4{:})));
        [found,where]=ismember(members,idx);
        assert(all(found));
        id=unique(group(where));
        assert(isscalar(id) && id>0 && ~seen(id) && isequal(idx(group==id),members));
        seen(id)=true;
    end
    assert(all(seen));
end
disp('Daily 4-D overlap and Southern Ocean reference memberships passed.');
end
