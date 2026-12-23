function [radius,daily,normalized,x,y] = spn(tracks,lon,lat,field,flag,factor,res,method,buffer)
%SPN Portable normalization. Both language front ends default to 'none'.
% For the upstream default pass 'linear' explicitly as the eighth argument.
if nargin<6, factor=[]; end
if nargin<7, res=[]; end
if nargin<8 || isempty(method), method='none'; end
if nargin<9, buffer=[]; end
[radius,daily,normalized,x,y]=spn_reference(tracks,lon,lat,field,flag,factor,res,method,buffer);
end
