function tracks = example_3d(show_plot)
% Full 731-day finite-positive regression. The source always wraps longitude.
if nargin==0, show_plot=true; end
root=getenv('MHW_DATA_DIR');
if isempty(root), root=fileparts(fileparts(mfilename('fullpath'))); end
a=load(fullfile(root,'mhw_ts.mat')); b=load(fullfile(root,'lonlatoi.mat'));
mask=isfinite(a.mhw_ts) & a.mhw_ts>0;
[tracks,audit]=mhwtrack(mask,b.lon_used,b.lat_used,4);
assert(all(audit(:,1)==audit(:,2)) && all(all(audit(:,3:6)==0)));
fprintf('%d retained events over %d days\n',numel(tracks),size(mask,3));
if show_plot
    ax=example_axes(1,2,1170,430,false,197);
    axes(ax(1)); imagesc(b.lon_used,b.lat_used,mean(mask,3)'); axis xy;
    example_scale(ax(1),'Fraction of days');
    example_panel(gca,1,'MHW occurrence',90:20:170,-50:10:-30);
    axes(ax(2)); plot(audit(:,7),'LineWidth',2); grid on
    xlabel('Day'); ylabel('Tracks');
    example_panel(gca,2,'Before duration filtering');
end
end
