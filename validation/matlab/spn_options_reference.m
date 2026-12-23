function spn_options_reference(root)
% Seam-spanning footprint, absolute day labels, unequal daily area and NaN.
addpath(root); setup_extremetracker();
lon=[0 1 2 3 357 358 359]'; lat=(-3:3)';
tr=struct('day',[47;48;49],'xloc',{{}},'yloc',{{}});
for j=1:3
    a=false(7); a([1 2 6 7],3:5)=true;
    if j==2, a(2,3)=false; end
    [x,y]=find(a); tr.xloc{j,1}=x; tr.yloc{j,1}=y;
end
data=reshape(sin(1:147),7,7,3); data(6,5,:)=NaN;
[radius,daily,normalized,x,y]=spn_reference(tr,lon,lat,data,1,1.2,27,'none',225);
save(fullfile(root,'test','fixtures','spn_options.mat'),'lon','lat','tr','data','radius','daily','normalized','x','y','-v7');
end
