function edges = load_seam_edges(path,key,grid_size)
%LOAD_SEAM_EDGES Read one-based undirected horizontal tile pairs.
if nargin<1 || isempty(path)
    root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
    path=fullfile(root,'data','llc_grid','seams.mat');
end
if nargin<2 || isempty(key), key='seamEdges'; end
if nargin<3, grid_size=[90 90 13]; end
validateattributes(grid_size,{'numeric'},{'vector','numel',3,'integer','positive','finite'});
grid=load(path,key);
edges=double(grid.(key));
validateattributes(edges,{'numeric'},{'ncols',2,'integer','positive','finite','<=',prod(grid_size)});
tile=floor((edges-1)/prod(grid_size(1:2)));
assert(all(tile(:,1)~=tile(:,2)),'A seam must cross tiles.');
assert(size(unique(sort(edges,2),'rows'),1)==size(edges,1),'Duplicate undirected seam pair.');
end
