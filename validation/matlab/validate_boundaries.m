function validate_boundaries(root)
% Independent membership tests. Isolate horizontal pairs from every other
% pair in the same batch, including within-tile diagonal neighbors.
addpath(root); setup_extremetracker();
g=load(fullfile(root,'data','llc_grid','seams.mat'));
oracle=readmatrix(fullfile(root,'data','llc_grid','spherical_vertex_pairs.csv'));
edges=double(g.seamEdges); n=size(edges,1); nh=90*90*13;
assert(isequal(sortrows(sort(edges,2)),sortrows(sort(oracle,2))));
assert(isequal(sortrows(sort(edges,2)),sortrows(sort(double([g.sharedEdges;g.cornerEdges]),2))));
assert(n==6910 && size(unique(sort(edges,2),'rows'),1)==n);
assert(all(floor((edges(:,1)-1)/8100)~=floor((edges(:,2)-1)/8100)));
adj=sparse([edges(:,1);edges(:,2)],[edges(:,2);edges(:,1)],1,nh,nh);
blocked=false(nh,1); batches=zeros(n,1); dims=[90 90 13 3 3];
for k=1:n
    pair=edges(k,:);
    b=find(~any(blocked(pair,:),1),1);
    if isempty(b), b=size(blocked,2)+1; blocked(:,b)=false; end
    batches(k)=b;
    for a=pair
        [i,j,tile]=ind2sub(dims(1:3),a);
        [ii,jj]=ndgrid(max(1,i-1):min(90,i+1),max(1,j-1):min(90,j+1));
        blocked(ii(:)+90*(jj(:)-1)+8100*(tile-1),b)=true;
        blocked(find(adj(:,a)),b)=true;
    end
end
[dz,dt]=ndgrid(-1:1,-1:1);
offsets=[dz(:),dt(:);2 0;-2 0;0 2;0 -2];
llc_count=zeros(size(offsets,1),max(batches));
for k=1:size(offsets,1)
    dz=offsets(k,1); dt=offsets(k,2);
    join=max(abs([dz dt]))<=1;
    for b=1:max(batches)
        p=edges(batches==b,:);
        a=p(:,1)+nh*(max(0,-dz)+3*max(0,-dt));
        c=p(:,2)+nh*(max(0,dz)+3*max(0,dt));
        mask=false(dims); mask([a;c])=true;
        tracks=track_mhw_4d_llc(mask,edges,'MinDuration',1,'Verbose',false);
        verify(tracks,'idx5',a,c,join);
        llc_count(k,b)=numel(tracks);
    end
    fprintf('LLC90 dz=%d dt=%d passed %d pairs in %d batches\n',dz,dt,n,max(batches));
end
% Identical i,j coordinates in different tile interiors must stay separate.
mask=false(dims); a=45+90*44; c=a+8100; mask([a c])=true;
verify(track_mhw_4d_llc(mask,'MinDuration',1,'Verbose',false),'idx5',a,c,false);
regular_count=zeros(5,5,5);
for dy=-2:2
    for dz=-2:2
        for dt=-2:2
            mask=false(8,5,5,5);
            a=sub2ind(size(mask),1,3,3,3);
            c=sub2ind(size(mask),8,3+dy,3+dz,3+dt);
            mask([a c])=true;
            tracks=track_mhw_4d_lonlat(mask,'MinDuration',1,'Verbose',false);
            verify(tracks,'idx4',a,c,max(abs([dy dz dt]))<=1);
            regular_count(dy+3,dz+3,dt+3)=numel(tracks);
        end
    end
end
mask=false(8,5,5,5); mask([1 40])=true;
verify(track_mhw_4d_lonlat(mask,'MinDuration',1,'Verbose',false),'idx4',1,40,false);
save(fullfile(root,'test','fixtures','boundaries.mat'),'batches','offsets','llc_count','regular_count','-v7');
fprintf('Verified %d LLC pairs and 125 regular offsets plus two controls.\n',n*size(offsets,1));
end

function verify(tracks,idx,a,c,join)
% Compare every index and owning component, independent of component IDs.
m=numel(a);
assert(numel(tracks)==m*(2-join));
actual=zeros(numel(tracks),1+join);
for j=1:numel(tracks)
    ix=vertcat(tracks(j).(idx){:});
    assert(numel(ix)==1+join && sum(tracks(j).nvoxels)==numel(ix));
    actual(j,:)=sort(double(ix(:)))';
end
if join, expected=sort([a c],2); else, expected=[a;c]; end
assert(isequal(sortrows(actual),sortrows(expected)));
end
