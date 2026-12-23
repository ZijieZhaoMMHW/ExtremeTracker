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
    ax=example_axes(2,3,1160,775,true);
    colormap(interp1([-10 0 10],[.09 .22 .47;1 1 1;.65 .06 .09],linspace(-10,10,257)));
    days=[1 peak n]; stages={'Onset','Peak','End'};
    for k=1:3
        j=days(k); axes(ax(1,k));
        imagesc(s.lon_used,s.lat_used,s.data_anom(:,:,j)'); axis xy; caxis([-10 10]); hold on
        contour(s.lon_used,s.lat_used,double(mask(:,:,j))',[.5 .5],'k','LineWidth',1.5);
        xlim([100 165]); ylim([-52 -8]);
        day=datestr(datenum(1982,1,1)+tr.day(j)-1,'dd mmm yyyy');
        example_panel(gca,k,day,110:15:155,-50:10:-10,false,k>1);
        axes(ax(2,k)); pcolor(2*x,2*y,daily{1}(:,:,j)); shading flat; axis equal; axis([-2.05 2.05 -2.05 2.05]);
        hold on; theta=linspace(0,2*pi,180);
        plot(cos(theta),sin(theta),'k--','LineWidth',1.1);
        caxis([-10 10]); xlabel('East / R'); xticks(-2:2:2); yticks(-2:2:2);
        if k==1, ylabel('North / R'); else, yticklabels({}); end
        example_panel(gca,k+3,stages{k});
    end
    example_scale(ax,'2 m air anomaly (K)');
end
end
