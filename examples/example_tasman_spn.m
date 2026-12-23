function [radius,daily,normalized] = example_tasman_spn(flag,show_plot)
% Normalize the complete 2015-2016 Tasman event and plot physical disk coordinates.
if nargin<1, flag=0; end
if nargin<2, show_plot=true; end
folder=getenv('MHW_TASMAN_DATA_DIR');
if isempty(folder), folder=fullfile(fileparts(fileparts(mfilename('fullpath'))),'data','tasman_sea'); end
tr=load(fullfile(folder,'tracks_tas.mat')); c=load(fullfile(folder,'lonlat_used.mat'));
a=load(fullfile(folder,'data_anom.mat'));
[radius,daily,normalized,x,y]=spn(tr.tracks,c.lon_used,c.lat_used,a.data_anom,flag,1,100,'none');
assert(isequaln(normalized(:,:,1),daily{1}(:,:,1)) && isequaln(normalized(:,:,5),daily{1}(:,:,end)));
if show_plot
    for k=1:5
        subplot(1,5,k); surf(x,y,normalized(:,:,k),'EdgeColor','none'); view(2);
        axis equal tight; caxis([0 5]); title(sprintf('t = %.2f',(k-1)/4))
    end
    colorbar; sgtitle(sprintf('SST anomaly (°C), radius %.1f km',radius));
end
end
