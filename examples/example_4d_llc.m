function tracks = example_4d_llc(show_plot)
% Use the first bundled seam with a depth-time diagonal.
if nargin==0, show_plot=true; end
root=fileparts(fileparts(mfilename('fullpath')));
g=load(fullfile(root,'data','llc_grid','seams.mat'));
ab=double(g.seamEdges(1,:)); nh=90*90*13;
mask=false(90,90,13,2,3); mask(ab(1))=true; mask(ab(2)+nh+2*nh)=true;
tracks=track_mhw_4d_llc(mask,'MinDuration',1,'Verbose',false);
assert(numel(tracks)==1);
if show_plot
    [i,j,tile,z,t]=ind2sub(size(mask),find(mask));
    scatter(t,z,120,tile,'filled'); set(gca,'YDir','reverse'); colorbar
    text(t+0.02,z,compose('Tile %d (%d,%d)',tile,i,j));
    xlabel('Local day'); ylabel('Depth index'); axis([0.5 3 0.5 2.5]);
    title('One event across two LLC tiles')
end
end
