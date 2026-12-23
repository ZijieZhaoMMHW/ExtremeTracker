function [smoothed,neighbors] = knn_smooth(data,lon,lat,ocean,k)
%KNN_SMOOTH Mean over k nearest wet centers by spherical distance.
% Rank by the haversine of angular distance, then linear index. The center
% participates. Ignore NaNs after selection. Reuse neighbors with convzz.
validateattributes(k,{'numeric'},{'scalar','finite','integer','positive'});
validateattributes(lon,{'numeric'},{'vector','real','finite'});
validateattributes(lat,{'numeric'},{'vector','real','finite','>=',-90,'<=',90});
assert(isequal(size(data),size(ocean),[numel(lon) numel(lat)]),'Incompatible grid sizes.');
assert(all(ocean(:)==0 | ocean(:)==1),'Use a binary ocean mask.');
[x,y]=ndgrid(double(lon(:)),double(lat(:))); wet=find(ocean(:)); neighbors=cell(size(data));
for i=1:numel(wet)
    p=wet(i);
    h=sind((y(wet)-y(p))/2).^2 + cosd(y(p))*cosd(y(wet)).*sind((x(wet)-x(p))/2).^2;
    ranks=floor(1e12*h+0.5);
    ranks(i)=-1;
    [~,order]=sort(ranks,'ascend');
    neighbors{p}=wet(order(1:min(k,end)));
end
smoothed=convzz(data,neighbors,ocean);
end
