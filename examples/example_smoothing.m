function [local,spherical] = example_smoothing(show_plot)
% Compare a rectangular coordinate window with the nearest wet centers.
if nargin==0, show_plot=true; end
lon=0:30:330; lat=-75:15:75; ocean=true(12,11); ocean(3:5,4:7)=false;
data=zeros(12,11); data([1 2 12],9:11)=1; data(~ocean)=NaN;
near=grid_nearby_index(lon,lat,30); local=convzz(data,near,ocean);
[spherical,neighbors]=knn_smooth(data,lon,lat,ocean,9);
assert(isequaln(spherical,convzz(data,neighbors,ocean)));
if show_plot
    values={data,local,spherical}; names={'Presence','Coordinate window','Spherical KNN'};
    ax=example_axes(1,3,1230,365,true);
    for i=1:3
        axes(ax(i)); z=values{i}';
        imagesc(lon,lat,z,'AlphaData',isfinite(z)); axis xy; caxis([0 1]);
        set(gca,'Color',[.78 .78 .78]);
        example_panel(gca,i,names{i},0:90:270,-60:30:60,false,i>1);
    end
    example_scale(ax,'Active fraction');
end
end
