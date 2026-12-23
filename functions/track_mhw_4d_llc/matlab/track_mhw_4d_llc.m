function [tracks, info] = track_mhw_4d_llc(mask, varargin)
% See track_llc_tilewise_4d_bwconncomp for name-value options.
if isempty(varargin) || ischar(varargin{1}) || isstring(varargin{1})
    assert(isequal([size(mask,1),size(mask,2),size(mask,3)],[90 90 13]), ...
        'Supply explicit seam edges for grids other than LLC90.');
    varargin = [{load_seam_edges()}, varargin];
end
[tracks, info] = track_llc_tilewise_4d_bwconncomp(mask, varargin{:});
end
