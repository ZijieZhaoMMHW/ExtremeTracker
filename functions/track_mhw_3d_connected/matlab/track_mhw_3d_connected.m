function [tracks,info] = track_mhw_3d_connected(mask,varargin)
%TRACK_MHW_3D_CONNECTED Direct lon x lat x time components, periodic in lon.
% Connectivity 26 includes diagonals. Connectivity 6 allows axial steps only.
% Time labels remap outputs after local adjacency has been established.
validateattributes(mask,{'logical','numeric'},{'nonempty','real'});
assert(ndims(mask)<=3,'Expected lon x lat x time.');
[nx,ny,nt]=size(mask);
p=inputParser;
addParameter(p,'Connectivity',26,@(x) isscalar(x) && ismember(x,[6 26]));
addParameter(p,'Time',[]);
addParameter(p,'MaskSize',[nx ny nt]);
addParameter(p,'MinDuration',5,@(x) isscalar(x) && x>=1);
addParameter(p,'Verbose',false);
addParameter(p,'SaveFile','');
parse(p,varargin{:});
o=p.Results; days=double(o.Time(:)); dims=double(o.MaskSize(:)');
if isempty(days), days=(1:nt)'; end
assert(numel(dims)==3 && isequal(dims(1:2),[nx ny]) && all(dims==fix(dims)),'Invalid MaskSize.');
assert(numel(days)==nt && all(days==fix(days) & days>=1 & days<=dims(3)),'Invalid Time.');
cc=bwconncomp_periodic_lon(mask,o.Connectivity);
tracks=struct('day',{},'idx3',{},'nvoxels',{});
for k=1:cc.NumObjects
    cells=cc.PixelIdxList{k};
    d=days(1+floor((cells-1)/(nx*ny)));
    [occupied,~,id]=unique(d(:));
    if numel(occupied)<o.MinDuration, continue; end
    ix=uint64(mod(cells(:)-1,nx*ny)+1)+uint64(d(:)-1)*uint64(nx*ny);
    tr.day=int32(occupied);
    tr.idx3=cell(numel(occupied),1);
    for j=1:numel(occupied), tr.idx3{j}=ix(id==j); end
    tr.nvoxels=uint32(cellfun(@numel,tr.idx3));
    tracks(end+1)=tr; %#ok<AGROW>
end
info=struct('method','direct_3d_periodic_lon_extension','mask_size',dims,...
    'connectivity',o.Connectivity,'n_raw_components',cc.NumObjects,...
    'n_tracks',numel(tracks),'min_duration',o.MinDuration);
if o.Verbose, fprintf('Direct 3-D produced %d tracks.\n',numel(tracks)); end
if ~isempty(o.SaveFile), save(o.SaveFile,'tracks','info','-v7.3'); end
end
