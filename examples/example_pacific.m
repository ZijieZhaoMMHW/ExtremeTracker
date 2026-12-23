function out = example_pacific(show_plot)
% Track the same regional input with daily overlap and direct connectivity.
if nargin<1, show_plot=true; end
s=load(fullfile(fileparts(mfilename('fullpath')),'..','data','cases','pacific.mat'));
% A dry border isolates the two ends of this crop on a periodic axis.
lon=[s.lon(1)-0.5 s.lon s.lon(end)+0.5];
mask=false(numel(lon),numel(s.lat),size(s.mask,3)); mask(2:end-1,:,:)=s.mask;
[overlap,audit]=mhwtrack(mask,lon,s.lat,1);
axial=track_mhw_3d_connected(mask,'Connectivity',6);
direct=track_mhw_3d_connected(mask,'Connectivity',26);
allPaths=track_mhw_3d_connected(mask,'MinDuration',1);
assert(all(audit(:,1)==audit(:,2)) && ~any(any(audit(:,3:6))));
assert(isequal(audit(:,1),reshape(sum(sum(mask,1),2),[],1)));
byDay=zeros(size(mask),'uint16'); byPath=byDay; allLabels=byDay;
for k=1:numel(overlap)
    t=overlap(k);
    for j=1:numel(t.day)
        x=double(t.xloc{j}(:)); y=double(t.yloc{j}(:));
        p=sub2ind(size(mask),x,y,repmat(double(t.day(j)),size(x)));
        byDay(p)=k;
    end
end
for k=1:numel(direct), byPath(vertcat(direct(k).idx3{:}))=k; end
for k=1:numel(allPaths), allLabels(vertcat(allPaths(k).idx3{:}))=k; end
assert(isequal(allLabels>0,mask));
assert(~any(byDay(~mask)) && ~any(byDay(:)>0 & byPath(:)==0));
for k=1:numel(overlap), assert(numel(unique(byPath(byDay==k)))==1); end
fprintf('Overlap %d, axial %d, direct %d, unfiltered %d\n',numel(overlap),numel(axial),numel(direct),numel(allPaths));
out=struct('overlap',overlap,'audit',audit,'axial',axial,'direct',direct,'byDay',byDay,'byPath',byPath);
if show_plot
    ax=example_axes(2,3,1180,625);
    views={byDay,byPath}; names={'Overlap','Direct'}; days=[1 40 61];
    % Use the same 19 event colors as the corresponding Julia notebook.
    colors=[20 117 110;208 96 50;57 91 154;191 69 116;113 86 159;188 137 27;...
        95 133 52;0 154 179;128 53 53;9 104 154;238 147 69;41 125 96;...
        155 114 189;206 71 99;131 174 71;65 56 136;0 134 148;171 106 54;99 121 151]/255;
    for j=1:2
        for k=1:3
            axes(ax(j,k));
            imagesc(s.lon-360,s.lat,views{j}(2:end-1,:,days(k))'); axis xy;
            n=double(max(views{j}(:))); colormap(gca,[1 1 1;colors(1:n,:)]); caxis([-.5 n+.5]);
            day=datestr(datenum(s.start,'yyyy-mm-dd')+days(k)-1,'dd mmm');
            example_panel(gca,3*(j-1)+k,[names{j} ', ' day],-130:15:-85,-15:5:15,j==1,k>1);
        end
    end
end
end
