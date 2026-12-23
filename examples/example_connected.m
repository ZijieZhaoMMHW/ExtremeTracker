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
    ax=example_axes(1,1,790,480,true);
    scatter(x,y,190,t,'filled'); xlabel('Longitude index'); ylabel('Latitude index');
    xlim([0 13]); ylim([2.5 4.5]); yticks(3:4); grid on
    bar=example_scale(ax,'Day'); bar.Ticks=1:6;
    example_panel(ax,0,'One 26-neighbor event');
end
end
