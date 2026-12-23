function [local,spherical] = example_smoothing(show_plot)
% Compare a rectangular coordinate window with the nearest wet centers.
if nargin==0, show_plot=true; end
lon=0:30:330; lat=-75:15:75; ocean=true(12,11); ocean(3:5,4:7)=false;
data=zeros(12,11); data([1 2 12],9:11)=1; data(~ocean)=NaN;
near=grid_nearby_index(lon,lat,30); local=convzz(data,near,ocean);
[spherical,neighbors]=knn_smooth(data,lon,lat,ocean,9);
assert(isequaln(spherical,convzz(data,neighbors,ocean)));
if show_plot
    values={data,local,spherical}; names={'Binary input','Coordinate window','Spherical KNN'};
    for i=1:3
        subplot(1,3,i); imagesc(lon,lat,values{i}'); axis xy; caxis([0 1]);
        xlabel('Longitude'); ylabel('Latitude'); title(names{i}); colorbar
    end
end
end
