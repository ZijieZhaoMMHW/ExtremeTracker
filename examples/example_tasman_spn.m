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
    ax=example_axes(1,5,1360,335,true);
    for k=1:5
        axes(ax(k)); surf(x,y,normalized(:,:,k),'EdgeColor','none'); view(2);
        axis equal; axis([-1.03 1.03 -1.03 1.03]); grid off; caxis([0 5]); xticks(-1:1); yticks(-1:1); xlabel('x / R');
        if k==1, ylabel('y / R'); else, yticklabels({}); end
        example_panel(gca,k,sprintf('t = %.2f',(k-1)/4));
    end
    example_scale(ax,'SST anomaly (°C)');
end
end
