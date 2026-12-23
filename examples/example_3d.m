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
    subplot(2,1,1); imagesc(b.lon_used,b.lat_used,mean(mask,3)'); axis xy; colorbar
    xlabel('Longitude (degrees E)'); ylabel('Latitude'); title('Fraction of days active')
    subplot(2,1,2); plot(audit(:,7)); xlabel('Day'); ylabel('Active tracks before duration filter')
end
end
