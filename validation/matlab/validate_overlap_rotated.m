function validate_overlap_rotated()
% Run validation/overlap_rotated.jl first to generate Julia masks and labels.
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); setup_extremetracker();
f=load(fullfile(root,'validation','results','overlap_rotated.mat'));
for k=1:48
    a=f.(sprintf('mask%d',k));
    target=f.(sprintf('out%d',k));
    daily=f.(sprintf('daily%d',k));
    n=1+(mod(k,3)==1); r=.5; if mod(k,2)==0,r=.3;end
    [tr,info]=track_mhw_4d_overlap_llc(a,f.edges,'MinVoxels',n,'OverlapRatio',r,'MinDuration',1,...
        'SharedEdges',f.shared,'XC',f.xc,'YC',f.yc);
    labels=zeros(size(a),'int32');
    for j=1:numel(tr)
        cells=double(vertcat(tr(j).idx5{:}));
        labels(cells)=j;
    end
    assert(isequal(labels,target) && isequal(info.daily,daily),'Mismatch in case %d.',k);
end
fprintf('Exact native labels and all five daily columns matched in 48 rotated-grid cases.\n');
end
