function tracks = example_4d_lonlat(show_plot)
% A longitude jump with a simultaneous change of latitude, depth and day.
if nargin==0, show_plot=true; end
mask=false(8,6,3,7);
mask(1,3,1,1)=true; mask(8,4,2,2)=true;
tracks=track_mhw_4d_lonlat(mask,'MinDuration',1,'Verbose',false);
assert(numel(tracks)==1);
if show_plot
    [i,j,z,t]=ind2sub(size(mask),find(mask));
    scatter3(i,j,z,125,t,'filled'); set(gca,'ZDir','reverse'); colorbar
    xlabel('Longitude index'); ylabel('Latitude index'); zlabel('Depth index');
    title('One cross-seam event colored by day');
end
end
