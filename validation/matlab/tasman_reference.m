function tasman_reference(root,data_root,method)
% Full original Tasman Sea case, using the preserved original MATLAB functions.
if nargin<3, method='none'; end
if strcmp(method,'linear'), prefix='matlab_upstream_linear'; else, prefix='matlab_tasman'; end
if nargin<2; data_root=fullfile(root,'data','tasman_sea'); end
addpath(root); setup_extremetracker();
if ~isfolder(fullfile(root,'validation','results')), mkdir(fullfile(root,'validation','results')); end
t=load(fullfile(data_root,'tracks_tas.mat'));
c=load(fullfile(data_root,'lonlat_used.mat'));
a=load(fullfile(data_root,'data_anom.mat'));
for norm_flag=0:1
 fprintf('MATLAB Tasman Sea: starting norm_flag=%d\n',norm_flag);
 timer=tic;
 evalc('[radius,snapshots,normalized,xunit,yunit]=spn_reference(t.tracks,c.lon_used,c.lat_used,a.data_anom,norm_flag,1,100,method);');
 elapsed_seconds=toc(timer);
 save(fullfile(root,'validation','results',sprintf('%s_spn_%d.mat',prefix,norm_flag)),...
  'radius','snapshots','normalized','xunit','yunit','norm_flag','elapsed_seconds','-v7');
 fprintf('MATLAB norm_flag=%d finished in %.6f seconds, radius %.9f km\n',norm_flag,elapsed_seconds,radius);
end
smoothing_reference(root,data_root);
end
