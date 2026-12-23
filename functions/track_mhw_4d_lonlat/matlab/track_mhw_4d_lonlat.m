function [tracks, info] = track_mhw_4d_lonlat(mask, varargin)
% See track_lonlat_4d_bwconncomp for name-value options.
[tracks, info] = track_lonlat_4d_bwconncomp(mask, varargin{:});
end
