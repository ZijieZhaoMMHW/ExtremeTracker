function out = example_normalization(show_plot)
% Compare event-only and full-field sampling on three bundled surface tracks.
if nargin<1, show_plot=true; end
root=fileparts(fileparts(mfilename('fullpath')));
stages=cell(1,2);
for flag=0:1
    f=load(fullfile(root,'test','fixtures',sprintf('spn_real_%d.mat',flag)));
    [r,daily,z,x,y]=spn(f.tr,f.lon,f.lat,f.anomaly,flag,1,100,'none');
    assert(max(abs(r(:)-f.radius(:)))<1e-8);
    assert(isequal(isnan(z),isnan(f.normalized)) && isequal(z==0,f.normalized==0));
    valid=isfinite(f.normalized);
    assert(max(abs(z(valid)-f.normalized(valid)))<1e-10);
    for k=1:numel(daily)
        assert(isequaln(daily{k}(:,:,1),z(:,:,1,k)));
        assert(isequaln(daily{k}(:,:,end),z(:,:,5,k)));
    end
    stages{flag+1}=z;
end
out=struct('radius',r,'event',stages{1},'field',stages{2});
if show_plot
    fields={stages{1}(:,:,:,1),stages{2}(:,:,:,1)};
    finite=[fields{1}(:);fields{2}(:)]; finite=finite(isfinite(finite));
    example_disks(x,y,fields,{'Event only','Full field'},[min(finite) max(finite)],'Field value');
end
end
