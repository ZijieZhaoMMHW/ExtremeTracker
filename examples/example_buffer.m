function out = example_buffer(show_plot)
% Change the interpolation source region while keeping the same sampling disk.
if nargin<1, show_plot=true; end
file=fullfile(fileparts(mfilename('fullpath')),'..','test','fixtures','spn_options.mat');
f=load(file);
args={f.tr,f.lon,f.lat,f.data,1,1.2,27,'none'};
[r0,~,plain,x0,y0]=spn(args{:},0);
[r,~,wide,x,y]=spn(args{:},225);
assert(isequal(r0,r) && isequal(x,x0) && isequal(y,y0));
assert(isequal(isnan(wide),isnan(f.normalized)));
valid=isfinite(f.normalized);
assert(max(abs(wide(valid)-f.normalized(valid)))<1e-10);
out=struct('radius',r,'plain',plain,'buffered',wide);
if show_plot
    example_disks(x,y,{plain,wide},{'0 km','225 km'},[-1 1],'Field value');
end
end
