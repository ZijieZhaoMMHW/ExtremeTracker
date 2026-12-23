function tracks = example_connected(show_plot)
% Compare diagonal motion across longitude 360 with axial and overlap rules.
if nargin==0, show_plot=true; end
mask=false(12,7,6);
for day=1:6
    mask(mod(day+9,12)+1,3+mod(day,2),day)=true;
end
tracks=track_mhw_3d_connected(mask);
axial=track_mhw_3d_connected(mask,'Connectivity',6,'MinDuration',1);
overlap=mhwtrack(mask,0:30:330,-3:3,1);
assert(numel(tracks)==1 && numel(axial)==6 && isempty(overlap));
if show_plot
    [x,y,t]=ind2sub(size(mask),find(mask));
    scatter(x,y,100,t,'filled'); colorbar; xlabel('Longitude index'); ylabel('Latitude index');
    title('One 26-neighbor event colored by day'); grid on
end
end
