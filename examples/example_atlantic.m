function out = example_atlantic(show_plot)
% Recompute a saved ECCO fraction and compare it with 49 wet neighbors.
if nargin<1, show_plot=true; end
s=load(fullfile(fileparts(mfilename('fullpath')),'..','data','cases','atlantic.mat'));
wet=logical(s.wet);
a=double(s.raw); a(~wet)=NaN;
window=grid_nearby_index(s.lon,s.lat,1.5);
box=convzz(a,window,wet);
[near,neighbors]=knn_smooth(a,s.lon,s.lat,wet,49);
assert(isequaln(near,convzz(a,neighbors,wet)));
% Exclude the three-cell halo when comparing to the full-grid window.
ix=4:numel(s.lon)-3; iy=4:numel(s.lat)-3;
assert(isequaln(box(ix,iy),s.window_reference(ix,iy)));
changed=(box>=0.5)~=(near>=0.5);
fprintf('Wet interior cells %d, threshold decisions changed %d\n',nnz(wet(ix,iy)),nnz(changed(ix,iy)));
out=struct('box',box,'near',near,'neighbors',{neighbors},'changed',changed);
if show_plot
    values={a,box,near}; names={'Presence','3-degree window','49 nearest wet centers'};
    figure('Color','w','Position',[80 120 1140 360]);
    for j=1:3
        subplot(1,3,j); z=values{j}(ix,iy)';
        imagesc(s.lon(ix)-360,s.lat(iy),z,'AlphaData',isfinite(z));
        axis xy; caxis([0 1]); colorbar; set(gca,'Color',[.82 .83 .85]);
        title(names{j}); xlabel('Longitude (degrees east)'); ylabel('Latitude (degrees north)');
    end
end
end
