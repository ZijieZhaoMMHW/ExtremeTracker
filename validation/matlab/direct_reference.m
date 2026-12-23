function direct_reference(root)
addpath(root); setup_extremetracker();
rng(958);
masks=cell(8,1); outputs=cell(8,2);
for i=1:8
    a=rand(9,6,8)<0.085;
    if i==1, a(:)=false; end
    if i==2, a(:)=false; a(1,1,1)=true; a(end,2,2)=true; end
    if i==3, a(:)=false; a(1,1,1)=true; a(end,end,1)=true; end
    masks{i}=a;
    for j=1:2
        conn=[6 26];
        outputs{i,j}=track_mhw_3d_connected(a,'Connectivity',conn(j),'MinDuration',1);
    end
end
daily=cell(size(masks));
for k=1:numel(masks)
    daily{k}=bwconncomp_periodic_lon(masks{k}(:,:,1));
end
days=[7 4 2 2 3 9 8 1];
remap=track_mhw_3d_connected(masks{5},'Time',days,'MaskSize',[9 6 9],'MinDuration',1);
lon=[0 1 45 180 315 359]; lat=[-90 -70 0 70 90];
data=reshape(1:30,6,5); data(2:7:30)=NaN;
ocean=true(size(data)); ocean([1 13])=false;
[smoothed,neighbors]=knn_smooth(data,lon,lat,ocean,4);
save(fullfile(root,'test','fixtures','direct.mat'),'masks','outputs','daily','days','remap','lon','lat','data','ocean','smoothed','neighbors','-v7');
end
