function out = example_australia(show_plot)
% A published ERA5 air-temperature case with an existing track and anomaly cube.
if nargin<1, show_plot=true; end
s=load(fullfile(fileparts(mfilename('fullpath')),'..','data','cases','australia_2013.mat'));
tr=s.tracks; n=numel(tr.day); mask=false(size(s.data_anom)); score=zeros(1,n);
for j=1:n
    ids=sub2ind(size(s.area_used),double(tr.xloc{j}(:)),double(tr.yloc{j}(:)));
    a=double(s.data_anom(:,:,j)); score(j)=sum(a(ids).*s.area_used(ids));
    mask(ids+(j-1)*numel(a))=true;
end
[~,peak]=max(score);
replay=track_mhw_3d_connected(mask);
assert(numel(replay)==1 && isequal(sort(double(vertcat(replay.idx3{:}))),find(mask)));
[r,daily,stages,x,y]=spn(tr,s.lon_used,s.lat_used,s.data_anom,1,2,50,'none',223);
assert(isequaln(stages,daily{1}(:,:,1:3:end)));
fprintf('Peak day %d of %d, R = %.3f km\n',peak,n,r);
out=struct('peak',peak,'score',score,'r',r,'daily',daily{1},'stages',stages,'x',x,'y',y,'replay',replay);
if show_plot
    figure('Color','w','Position',[80 120 1080 640]);
    days=[1 peak n];
    for k=1:3
        j=days(k); subplot(2,3,k);
        imagesc(s.lon_used,s.lat_used,s.data_anom(:,:,j)'); axis xy; caxis([-10 10]); hold on
        contour(s.lon_used,s.lat_used,double(mask(:,:,j))',[.5 .5],'k','LineWidth',1.3);
        xlim([100 165]); ylim([-52 -8]); xlabel('Longitude (degrees east)'); ylabel('Latitude');
        title(datestr(datenum(1982,1,1)+tr.day(j)-1,'dd mmm yyyy'));
        subplot(2,3,k+3); pcolor(2*x,2*y,daily{1}(:,:,j)); shading flat; axis equal tight
        caxis([-10 10]); xlabel('East / R'); ylabel('North / R'); title('2 m air anomaly (K)'); colorbar
    end
end
end
