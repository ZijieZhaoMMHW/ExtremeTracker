function cc = bwconncomp_periodic_lon(mask,connectivity)
%BWCONNCOMP_PERIODIC_LON Periodic first axis, bounded latitude and time.
% The default for one image is 8. Pass 6 or 26 for a time volume,
% including a single-day time volume with trailing singleton dimensions.
validateattributes(mask,{'numeric','logical'},{'real','nonempty'});
assert(ndims(mask)<=3,'Expected an image or a time volume.');
if nargin<2
    if ismatrix(mask), connectivity=8; else, connectivity=26; end
end
if connectivity==8 && ismatrix(mask)
    cc=daily_components(mask~=0);
    return
end
assert(isscalar(connectivity) && ismember(connectivity,[6 26]),'Expected 6 or 26 neighbors.');
[nx,ny,nt]=size(mask);
conn=connectivity;
if nt==1, conn=4+4*(conn==26); end
cc=bwconncomp(mask~=0,conn);
labels=labelmatrix(cc); n=cc.NumObjects;
% Only boundary pixels can introduce new unions. Preserve isolated nodes.
left=reshape(labels(1,:,:),ny,nt);
right=reshape(labels(end,:,:),ny,nt);
[y,t]=find(left); edges=zeros(0,2);
for dy=-1:1
    for dt=-1:1
        if connectivity==6 && (dy~=0 || dt~=0), continue; end
        use=y+dy>=1 & y+dy<=ny & t+dt>=1 & t+dt<=nt;
        a=left(sub2ind([ny nt],y(use),t(use)));
        b=right(sub2ind([ny nt],y(use)+dy,t(use)+dt));
        ok=b>0 & a~=b;
        edges=[edges; reshape(double(a(ok)),[],1), reshape(double(b(ok)),[],1)]; %#ok<AGROW>
    end
end
groups=conncomp(graph(edges(:,1),edges(:,2),[],n),'OutputForm','cell');
pixels=cell(numel(groups),1);
for k=1:numel(groups)
    pixels{k}=sort(vertcat(cc.PixelIdxList{groups{k}}));
end
cc.Connectivity=connectivity;
cc.ImageSize=[nx ny nt];
cc.NumObjects=numel(pixels);
cc.PixelIdxList=pixels;
end

function D = daily_components(mask)
% 8-connected components with periodic wrapping along the longitude axis
% (the first dimension of mhw: lon x lat x time).
D = bwconncomp(mask,8);
nx = size(mask,1);
ny = size(mask,2);

if nx < 2 || D.NumObjects < 2
    return
end

labels = zeros(size(mask),'uint32');
for obj = 1:D.NumObjects
    labels(D.PixelIdxList{obj}) = obj;
end

parent = 1:D.NumObjects;
did_merge = false;
for y = 1:ny
    label1 = double(labels(1,y));
    if label1 == 0
        continue
    end

    y_range = max(1,y-1):min(ny,y+1);
    edge_labels = double(labels(nx,y_range));
    edge_labels = edge_labels(edge_labels > 0);
    for k = 1:numel(edge_labels)
        label2 = edge_labels(k);
        root1 = find_root(parent,label1);
        root2 = find_root(parent,label2);
        if root1 ~= root2
            parent(root2) = root1;
            did_merge = true;
        end
    end
end

if ~did_merge
    return
end

root_map = zeros(1,D.NumObjects);
new_pixel_idx_list = {};
for obj = 1:D.NumObjects
    root = find_root(parent,obj);
    if root_map(root) == 0
        new_pixel_idx_list{end+1,1} = D.PixelIdxList{obj}; %#ok<AGROW>
        root_map(root) = numel(new_pixel_idx_list);
    else
        new_idx = root_map(root);
        new_pixel_idx_list{new_idx,1} = [new_pixel_idx_list{new_idx,1}; D.PixelIdxList{obj}]; %#ok<AGROW>
    end
end

D.PixelIdxList = new_pixel_idx_list;
D.NumObjects = numel(new_pixel_idx_list);
end

function root = find_root(parent,idx)
root = idx;
while parent(root) ~= root
    root = parent(root);
end
end
