function [tracks,info]=track_mhw_4d_overlap_llc(mask,varargin)
%TRACK_MHW_4D_OVERLAP_LLC Daily volume overlap on native i,j,tile,depth,day.
% [tracks,info]=track_mhw_4d_overlap_llc(mask,optionalSeamEdges,Name,Value,...)
% Defaults: MinVoxels 125, OverlapRatio 0.5, MinDuration 5. No smoothing.
% Optional Time and MaskSize give one-based global days and idx5. A gap ends a
% track. SharedEdges specifies which seam pairs share an edge during repair.
% XC and YC are horizontal longitude and latitude arrays in degrees. LLC90
% geometry is bundled. For other grids supply centers for multi-tile mergers.
validateattributes(mask,{'numeric','logical'},{'real','nonempty'});
assert(ndims(mask)<=5,'Expected i x j x tile x depth x day.');
[ni,nj,nf,nz,nt]=size(mask);
dims=[ni nj nf nz]; shape=dims(1:3);
native=isequal(shape,[90 90 13]);
if ~isempty(varargin) && isnumeric(varargin{1})
    edges=varargin{1};
    varargin=varargin(2:end);
else
    assert(native,'Supply seam edges for a custom grid.');
    edges=load_seam_edges();
end
edges=check_pairs(edges,shape);
p=inputParser;
valid=@(x) isnumeric(x)&&isreal(x)&&isscalar(x)&&isfinite(x)&&x>=1&&x==fix(x);
addParameter(p,'MinVoxels',125,valid);
addParameter(p,'MinDuration',5,valid);
addParameter(p,'OverlapRatio',0.5,@(x) isnumeric(x)&&isreal(x)&&isscalar(x)&&x>0&&x<=1);
addParameter(p,'Time',1:nt);
addParameter(p,'MaskSize',[dims nt]);
addParameter(p,'SharedEdges',[]);
addParameter(p,'XC',[]);
addParameter(p,'YC',[]);
parse(p,varargin{:});
opt=p.Results;
validateattributes(opt.MaskSize,{'numeric'},{'real','integer','positive','finite','vector','numel',5});
full=double(opt.MaskSize(:)');
assert(isequal(full(1:4),dims),'Spatial dimensions do not match.');
validateattributes(opt.Time,{'numeric'},{'real','integer','positive','finite','vector','numel',nt,'<=',full(5)});
days=double(opt.Time(:));
assert(all(diff(days)>0),'Days must increase strictly.');
if ismember('SharedEdges',p.UsingDefaults)
    if native
        shared=ismember(edges,sort(load_seam_edges([],'sharedEdges'),2),'rows');
    else
        shared=true(size(edges,1),1);
    end
else
    table=check_pairs(opt.SharedEdges,shape);
    shared=ismember(edges,table,'rows');
    assert(nnz(shared)==size(table,1),'SharedEdges must be a subset of the seam table.');
end
xc=opt.XC; yc=opt.YC;
if isempty(xc) && isempty(yc)
    if native
        root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
        c=load(fullfile(root,'data','llc_grid','centers.mat'),'XC','YC');
        xc=c.XC; yc=c.YC;
    end
else
    for v={xc,yc}
        validateattributes(v{1},{'numeric'},{'real','finite','size',shape});
    end
    assert(all(abs(yc(:))<=90),'YC must be in degrees latitude.');
end
grid=struct('dims',dims,'edges',edges,'shared',shared,'xc',double(xc),'yc',double(yc));
label=@(day) llc_overlap_groups(find(day),grid,false);
assign=@(part,prior) assign_llc(part,prior,grid);
[tracks,info]=extremetracker_volume_overlap(mask,dims,days,opt,label,assign);
info.mask_size=full;
info.grid_size=dims;
info.index_field='idx5';
info.n_seam_edges=size(edges,1);
info.n_shared_edges=nnz(shared);
end

function edges=check_pairs(pairs,shape)
validateattributes(pairs,{'numeric'},{'2d','ncols',2,'real','finite','integer','positive','<=',prod(shape)});
edges=sort(double(pairs),2);
tiles=floor((edges-1)/prod(shape(1:2)));
assert(all(tiles(:,1)~=tiles(:,2)),'Each seam must cross tiles.');
assert(size(unique(edges,'rows'),1)==size(edges,1),'Duplicate undirected seam pair.');
end

function buckets=assign_llc(part,prior,grid)
% A single tile has the same index geometry as the regular tracker.
dims=grid.dims;
nh=prod(dims(1:3));
allcells=[part;vertcat(prior{:})];
tile=mod(floor((allcells-1)/prod(dims(1:2))),dims(3));
cross=any(tile~=tile(1));
owner=zeros(numel(part),1);
for k=1:numel(prior)
    owner(ismember(part,prior{k}))=k;
end
free=find(owner==0);
if ~isempty(free)
    if cross
        assert(~isempty(grid.xc),'Supply XC and YC for cross-tile mergers with new voxels.');
        scale=local_spacing(unique(mod(part-1,nh)+1),grid);
        point=xyz(mod(part(free)-1,nh)+1,grid);
        level=floor((part(free)-1)/nh)+1;
    else
        [x,y,~,level]=ind2sub(dims,part(free));
    end
    best=inf(size(free));
    for k=1:numel(prior)
        [a,b,~,z]=ind2sub(dims,prior{k});
        if cross
            center=sum(xyz(mod(prior{k}-1,nh)+1,grid),1);
            assert(norm(center)>1e-12*numel(prior{k}),'Undefined spherical centroid.');
            d=sum((point-center/norm(center)).^2,2)/scale^2+(level-mean(z)).^2;
        else
            d=(x-mean(a)).^2+(y-mean(b)).^2+(level-mean(z)).^2;
        end
        take=d<best;
        if cross && k>1, take=d<best-1e-10*max(1,best); end
        best(take)=d(take);
        owner(free(take))=k;
    end
end
buckets=cell(numel(prior),1);
for k=1:numel(prior), buckets{k}=part(owner==k); end
% Repair each disconnected share, preserving its largest fragment.
for i=1:numel(buckets)
    pieces=llc_overlap_groups(buckets{i},grid,true);
    if numel(pieces)<2, continue; end
    [~,main]=max(cellfun(@numel,pieces));
    for h=1:numel(pieces)
        if h==main, continue; end
        for j=1:numel(buckets)
            if j==i, continue; end
            joined=[buckets{j};pieces{h}];
            if numel(llc_overlap_groups(joined,grid,true))<=numel(llc_overlap_groups(buckets{j},grid,true))
                buckets{j}=joined;
                buckets{i}=setdiff(buckets{i},pieces{h});
                break
            end
        end
    end
end
end

function v=xyz(h,g)
lon=reshape(g.xc(h(:)),[],1)*pi/180;
lat=reshape(g.yc(h(:)),[],1)*pi/180;
v=[cos(lat).*cos(lon),cos(lat).*sin(lon),sin(lat)];
end

function step=local_spacing(h,g)
ni=g.dims(1); nj=g.dims(2);
steps=[];
v=xyz(h,g);
if ni>1
    u=h+1-2*(mod(h,ni)==0);
    steps=sqrt(sum((v-xyz(u,g)).^2,2));
end
if nj>1
    u=h+ni-2*ni*(mod(h-1,ni*nj)>=ni*(nj-1));
    steps=[steps;sqrt(sum((v-xyz(u,g)).^2,2))];
end
if isempty(steps), step=1; else, step=median(steps); end
assert(step>0,'Grid centers give zero local spacing.');
end
