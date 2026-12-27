function [tracks,info] = track_mhw_4d_overlap(mask,varargin)
%TRACK_MHW_4D_OVERLAP Link daily 26-connected volumes without smoothing.
% Sun et al. (2023), doi:10.1038/s41561-023-01325-w, tracking stage only.
% Input is a binary longitude x latitude x depth x day mask.
% Name-value options: MinVoxels (125), OverlapRatio (0.5), MinDuration (5),
% PeriodicLon (false). Each track contains day, idx4 and nvoxels.
% info.daily includes input and retained voxels, active tracks, splits
% and mergers for each day before the duration filter.
validateattributes(mask,{'numeric','logical'},{'real','nonempty'});
assert(ndims(mask)<=4,'Expected longitude x latitude x depth x day.');
p=inputParser;
positiveInteger=@(x) isnumeric(x)&&isreal(x)&&isscalar(x)&&isfinite(x)&&x>=1&&x==fix(x);
addParameter(p,'MinVoxels',125,positiveInteger);
addParameter(p,'MinDuration',5,positiveInteger);
addParameter(p,'OverlapRatio',0.5,@(x) isnumeric(x)&&isreal(x)&&isscalar(x)&&x>0&&x<=1);
addParameter(p,'PeriodicLon',false,@(x) islogical(x)&&isscalar(x));
parse(p,varargin{:});
opt=p.Results;
[nx,ny,nz,nt]=size(mask);
dims=[nx ny nz];
label=@(day) groups3(day,26,opt.PeriodicLon);
assign=@(part,prior) apportion(part,prior,dims,opt.PeriodicLon);
[tracks,info]=extremetracker_volume_overlap(mask,dims,1:nt,opt,label,assign);
info.periodic_lon=opt.PeriodicLon;
info=orderfields(info,{'min_voxels','overlap_ratio','min_duration','periodic_lon', ...
    'n_raw_components','n_tracks','daily'});
end

function groups=groups3(mask,conn,periodic)
% Join opposite faces only when the 3-D stencil allows that offset.
if size(mask,3)==1, local=8; else, local=conn; end
cc=bwconncomp(mask,local);
groups=cc.PixelIdxList(:);
if periodic && cc.NumObjects>1
    labels=labelmatrix(cc);
    [~,ny,nz]=size(mask);
    left=reshape(labels(1,:,:),ny,nz);
    right=reshape(labels(end,:,:),ny,nz);
    roots=1:cc.NumObjects;
    [yy,zz]=find(left);
    for dy=-1:1
        for dz=-1:1
            if conn==18 && dy~=0 && dz~=0, continue; end
            ok=yy+dy>=1 & yy+dy<=ny & zz+dz>=1 & zz+dz<=nz;
            a=left(sub2ind([ny,nz],yy(ok),zz(ok)));
            b=right(sub2ind([ny,nz],yy(ok)+dy,zz(ok)+dz));
            for j=reshape(find(b>0 & a~=b),1,[])
                u=roots(a(j)); v=roots(b(j));
                if u~=v, roots(roots==max(u,v))=min(u,v); end
            end
        end
    end
    for j=1:numel(groups)
        if roots(j)~=j
            groups{roots(j)}=[groups{roots(j)}(:);groups{j}(:)];
        end
    end
    groups=groups(roots==1:cc.NumObjects);
end
groups=groups(:);
for j=1:numel(groups), groups{j}=sort(groups{j}(:)); end
if ~isempty(groups)
    [~,ord]=sort(cellfun(@(v) v(1),groups));
    groups=groups(ord);
end
end

function cells=apportion(part,prior,dims,periodic)
% Preserve old footprints before assigning new voxels by index distance.
nx=dims(1);
centers=zeros(numel(prior),3);
owner=zeros(numel(part),1);
for j=1:numel(prior)
    owner(ismember(part,prior{j}))=j;
    [x,y,z]=ind2sub(dims,prior{j});
    if periodic
        u=unique(x(:));
        [~,k]=max(diff([u;u(1)+nx]));
        first=u(mod(k,numel(u))+1);
        x(x<first)=x(x<first)+nx;
    end
    centers(j,:)=[mean(x),mean(y),mean(z)];
end
free=find(owner==0);
if ~isempty(free)
    [x,y,z]=ind2sub(dims,part(free));
    best=inf(size(free));
    for j=1:numel(prior)
        dx=x-centers(j,1);
        if periodic, dx=mod(dx+nx/2,nx)-nx/2; end
        d=dx.^2+(y-centers(j,2)).^2+(z-centers(j,3)).^2;
        take=d<best;
        owner(free(take))=j;
        best(take)=d(take);
    end
end
cells=cell(numel(prior),1);
for j=1:numel(cells), cells{j}=part(owner==j); end
% Repair disconnected fragments of each share using 18 neighbours.
for i=1:numel(cells)
    pieces=fragments(cells{i},dims,periodic);
    if numel(pieces)<2, continue; end
    [~,main]=max(cellfun(@numel,pieces));
    for k=1:numel(pieces)
        if k==main, continue; end
        for j=1:numel(cells)
            if i==j, continue; end
            joined=[cells{j};pieces{k}];
            if numel(fragments(joined,dims,periodic))<=numel(fragments(cells{j},dims,periodic))
                cells{j}=joined;
                cells{i}=setdiff(cells{i},pieces{k});
                break
            end
        end
    end
end
end

function pieces=fragments(cells,dims,periodic)
% A local bounding box keeps repairs small. Preserve x when crossing a seam.
[x,y,z]=ind2sub(dims,cells);
origin=[min(x),min(y),min(z)]-1;
extent=[max(x),max(y),max(z)]-origin;
wrap=periodic && extent(1)==dims(1);
small=false(extent);
small(sub2ind(extent,x-origin(1),y-origin(2),z-origin(3)))=true;
pieces=groups3(small,18,wrap);
for k=1:numel(pieces)
    [i,j,h]=ind2sub(extent,pieces{k});
    pieces{k}=sub2ind(dims,i+origin(1),j+origin(2),h+origin(3));
end
end
