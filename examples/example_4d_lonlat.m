function tracks = example_4d_lonlat(show_plot)
% A longitude jump with a simultaneous change of latitude, depth and day.
if nargin==0, show_plot=true; end
mask=false(8,6,3,7);
mask(1,3,1,1)=true; mask(8,4,2,2)=true;
tracks=track_mhw_4d_lonlat(mask,'MinDuration',1,'Verbose',false);
assert(numel(tracks)==1);
if show_plot
    [i,j,z,t]=ind2sub(size(mask),find(mask));
    ax=example_axes(1,1,820,550,true);
    scatter3(i,j,z,170,t,'filled'); set(gca,'ZDir','reverse');
    xlabel('Longitude index'); ylabel('Latitude index'); zlabel('Depth index');
    xticks(1:8); yticks(3:4); zticks(1:2); grid on
    bar=example_scale(ax,'Day'); bar.Ticks=1:2;
    example_panel(gca,0,'One event across the longitude seam');
end
end
