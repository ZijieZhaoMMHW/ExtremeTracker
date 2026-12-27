function [tracks,info]=extremetracker_volume_overlap(mask,dims,days,opt,label,assign)
% Shared daily matching and ownership checks for regular and LLC grids.
nt=numel(days);
n=prod(dims);
key=sprintf('idx%d',numel(dims)+1);
mask=reshape(mask,n,nt);
empty=struct('day',zeros(0,1,'int32'),key,{cell(0,1)},'nvoxels',zeros(0,1,'uint32'));
tracks=repmat(empty,0,1);
active=zeros(0,1);
old=cell(0,1);
daily=zeros(nt,5);
for t=1:nt
    if t>1 && days(t)~=days(t-1)+1
        active=zeros(0,1);
        old=cell(0,1);
    end
    day=reshape(mask(:,t),dims);
    assert(all(day(:)==0 | day(:)==1),'Supply a binary mask without missing values.');
    parts=label(logical(day));
    parts=parts(cellfun(@numel,parts)>=opt.MinVoxels);
    object=zeros(n,1,'uint32');
    for j=1:numel(parts)
        object(parts{j})=j;
    end
    claims=cell(numel(parts),1);
    splits=0;
    for i=1:numel(old)
        ids=double(object(old{i}));
        ids=ids(ids>0);
        if isempty(ids), continue; end
        [matches,~,which]=unique(ids);
        counts=accumarray(which(:),1);
        threshold=min(numel(old{i}),cellfun(@numel,parts(matches)));
        hits=matches(counts./threshold(:)>=opt.OverlapRatio);
        splits=splits+(numel(hits)>1);
        for j=hits(:)'
            claims{j}(end+1)=i;
        end
    end
    current=cell(numel(active),1);
    for j=1:numel(parts)
        ids=claims{j};
        if isempty(ids)
            tracks(end+1,1)=empty; %#ok<AGROW>
            active(end+1,1)=numel(tracks); %#ok<AGROW>
            current{end+1,1}=parts{j}; %#ok<AGROW>
        elseif numel(ids)==1
            current{ids}=[current{ids};parts{j}];
        else
            buckets=assign(parts{j},old(ids));
            for h=1:numel(ids)
                i=ids(h);
                current{i}=[current{i};buckets{h}];
            end
        end
    end
    keep=~cellfun(@isempty,current);
    active=active(keep);
    old=current(keep);
    for i=1:numel(active)
        k=active(i);
        cells=sort(old{i}(:));
        assert(all(object(cells)>0)&&all(diff(cells)>0),'Duplicate or invalid voxel.');
        object(cells)=0;
        tracks(k).day(end+1,1)=int32(days(t));
        tracks(k).(key){end+1,1}=uint64(cells+(days(t)-1)*n);
        tracks(k).nvoxels(end+1,1)=uint32(numel(cells));
    end
    assert(~any(object),'Unassigned voxels in retained volumes.');
    daily(t,:)=[nnz(day),sum(cellfun(@numel,old)),numel(old),splits,sum(cellfun(@numel,claims)>1)];
end
nraw=numel(tracks);
tracks=tracks(arrayfun(@(tr) numel(tr.day)>=opt.MinDuration,tracks));
info=struct('min_voxels',opt.MinVoxels,'overlap_ratio',opt.OverlapRatio, ...
    'min_duration',opt.MinDuration, ...
    'n_raw_components',nraw,'n_tracks',numel(tracks),'daily',daily);
end
