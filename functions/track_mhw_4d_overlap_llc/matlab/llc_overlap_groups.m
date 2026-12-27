function groups=llc_overlap_groups(cells,grid,repair)
% Internal. Label occupied cells in each tile, then join only declared seams.
% At a corner-only contact, a depth step is excluded during 18-neighbour repair.
if isempty(cells), groups=cell(0,1); return; end
cells=sort(double(cells(:)));
dims=grid.dims; nh=prod(dims(1:3));
[x,y,t,z]=ind2sub(dims,cells);
label=zeros(size(cells)); count=0;
for tile=unique(t(:))'
    at=find(t==tile);
    lo=[min(x(at)),min(y(at)),min(z(at))]-1;
    shape=[max(x(at)),max(y(at)),max(z(at))]-lo;
    pos=sub2ind(shape,x(at)-lo(1),y(at)-lo(2),z(at)-lo(3));
    local=false(shape);
    local(pos)=true;
    conn=26;
    if repair, conn=18; end
    if shape(3)==1, conn=8; end
    cc=bwconncomp(local,conn);
    map=labelmatrix(cc);
    label(at)=count+reshape(double(map(pos(:))),[],1);
    count=count+cc.NumObjects;
end
if count>1 && ~isempty(grid.edges) && any(t~=t(1))
    % Sparse lookup by native horizontal index and depth.
    h=mod(cells-1,nh)+1;
    lookup=sparse(h,z,label,nh,dims(4));
    a=grid.edges(:,1); b=grid.edges(:,2);
    touch=any(lookup(a,:),2)&any(lookup(b,:),2);
    if any(touch)
        rows=find(touch);
        left=full(lookup(a(rows),:)); right=full(lookup(b(rows),:));
        pairs=[left(:),right(:)];
        if dims(4)>1
            if repair
                left=left(grid.shared(rows),:);
                right=right(grid.shared(rows),:);
            end
            u=left(:,1:end-1); v=right(:,2:end);
            w=left(:,2:end); q=right(:,1:end-1);
            pairs=[pairs;u(:),v(:);w(:),q(:)];
        end
        pairs=pairs(all(pairs>0,2),:);
        if ~isempty(pairs)
            links=sparse(pairs(:,1),pairs(:,2),1,count,count);
            bins=conncomp(graph(links+links'));
            label=reshape(bins(label),[],1);
        end
    end
end
% IDs follow the first occupied column-major index, independent of edge order.
[~,~,bin]=unique(label);
groups=accumarray(bin,cells,[],@(v){sort(v(:))});
[~,ord]=sort(cellfun(@(v) v(1),groups));
groups=groups(ord);
end
