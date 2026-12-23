function [radius_s,sst_sp,sst_spn_full,x_full,y_full]=spn_reference(tracks,lon_used,lat_used,data_anom,norm_flag,radius_factor,res,extrap_method,buffer_km)
% Spatial and temporal normalization of tracked events.
% spn(tracks,lon_used,lat_used,data_anom,norm_flag) uses R, 100, 'linear'.
% Optional inputs: radius_factor is a multiple of the lifetime radius R;
% res is the number of radial and angular samples; extrap_method is
% 'linear' or 'none'. Pass [] to use the default for an individual input.
% As in the original function, data_anom starts on the earliest track day
% and contains one field ordered as longitude x latitude x day.
% norm_flag==0 sets values outside the daily footprint boundary to zero.
% Otherwise the environmental field is retained. Input NaNs are preserved
% as missing samples. There is no separate land mask.
% buffer_km (default 0) adds source points around the disk for linear
% interpolation. The output radius stays at radius_factor*R.
%
% radius_s is the unscaled lifetime radius (km). sst_sp{i} contains daily
% maps and sst_spn_full(:,:,1:5,i) contains onset, 1/4, 1/2, 3/4 and end.
% x_full,y_full are unit-disk coordinates: its rim is radius_factor*R km.

if nargin<6 || isempty(radius_factor)
    radius_factor=1;
end
if nargin<7 || isempty(res)
    res=100;
end
if nargin<8 || isempty(extrap_method)
    extrap_method='linear';
end
if nargin<9 || isempty(buffer_km)
    buffer_km=0;
end
validateattributes(buffer_km,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(radius_factor,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(res,{'numeric'},{'scalar','real','finite','integer','>=',4});
if ~((ischar(extrap_method) && isrow(extrap_method)) || ...
        (isstring(extrap_method) && isscalar(extrap_method)))
    error('spn:ExtrapMethod','Use ''none'' or ''linear'' for extrap_method.');
end
extrap_method=lower(char(extrap_method));
if ~ismember(extrap_method,{'none','linear'})
    error('spn:ExtrapMethod','Use ''none'' or ''linear'' for extrap_method.');
end
res=double(res);
radius_factor=double(radius_factor);
[lat2,lon2]=meshgrid(double(lat_used),double(lon_used));
if size(data_anom,1)~=size(lon2,1) || size(data_anom,2)~=size(lon2,2)
    error('spn:GridSize','The first two data dimensions must match lon_used and lat_used.');
end
[radius_angle,radius_range]=meshgrid(linspace(0,2*pi,res),linspace(0,1,res));
x_full=radius_range.*sin(radius_angle);
y_full=radius_range.*cos(radius_angle);
ntrack=numel(tracks);
radius_s=NaN(ntrack,1);
sst_sp=cell(ntrack,1);
t_used=0:0.25:1;
sst_spn_full=NaN(res,res,length(t_used),ntrack);
if ntrack==0
    return
end
tracks_new=reshape(struct2cell(tracks),[],ntrack);
t_min=min(cellfun(@min,tracks_new(1,:)));

for i=1:ntrack
    t_here=double(tracks_new{1,i}(:))-double(t_min)+1;
    xloc=tracks_new{2,i};
    yloc=tracks_new{3,i};
    nd=length(t_here);

    %% Daily centers and maximum radius over the event lifetime
    center_s=NaN(nd,2);
    radius_sp=NaN(nd,1);
    for j=1:nd
        idx_here=sub2ind(size(lon2),xloc{j}(:),yloc{j}(:));
        lon_here=lon2(idx_here);
        lat_here=lat2(idx_here);
        % Unwrap relative to the first occupied cell before taking the mean.
        lon_here=lon_here(1)+mod(lon_here-lon_here(1)+180,360)-180;
        center_s(j,:)=[mod(mean(lon_here),360),mean(lat_here)];
        [lond,latd]=geodist(center_s(j,2),lat_here,center_s(j,1),lon_here);
        radius_sp(j)=max(hypot(lond,latd));
    end
    radius_s(i)=max(radius_sp);
    radius_here=radius_factor*radius_s(i);
    x_here=radius_here*x_full;
    y_here=radius_here*y_full;

    %% Spatial normalization of each daily field
    sst_s=NaN(res,res,nd);
    for j=1:nd
        mhw_here=data_anom(:,:,t_here(j),1);
        idx_here=sub2ind(size(lon2),xloc{j}(:),yloc{j}(:));
        if radius_here==0
            sst_s(:,:,j)=double(mhw_here(idx_here(1)));
            continue
        end
        [lond,latd]=geodist(center_s(j,2),lat2,center_s(j,1),lon2);
        if buffer_km>0
            ids=find(lond.^2+latd.^2<=(radius_here+double(buffer_km))^2);
        else
            ids=find(abs(lond)<=radius_here & abs(latd)<=radius_here);
            in=inpolygon(lond(ids),latd(ids),x_here(end,:),y_here(end,:));
            ids=ids(in);
        end
        sst_b_here=NaN(res,res);
        points=[lond(ids),latd(ids)];
        if size(points,1)>=3 && rank(points-points(1,:))==2
            F=scatteredInterpolant(lond(ids),latd(ids),double(mhw_here(ids)),'linear',extrap_method);
            sst_b_here=F(x_here,y_here);
        end
        if norm_flag==0
            lon2k=lond(idx_here);
            lat2k=latd(idx_here);
            k=1:numel(lon2k);
            if numel(k)>=3 && rank([lon2k-lon2k(1),lat2k-lat2k(1)])==2
                k=boundary(lon2k,lat2k,1);
                if isempty(k)
                    k=1:numel(lon2k);
                end
            end
            in=inpolygon(x_here,y_here,lon2k(k),lat2k(k));
            sst_b_here(~in)=0;
        end
        sst_s(:,:,j)=sst_b_here;
    end
    sst_sp{i}=sst_s;

    %% Temporal normalization: onset is day 1, end is day nd
    for k=1:length(t_used)
        pos=1+(nd-1)*t_used(k);
        lo=floor(pos);
        hi=ceil(pos);
        if lo==hi
            sst_spn_full(:,:,k,i)=sst_s(:,:,lo);
        else
            w=pos-lo;
            sst_spn_full(:,:,k,i)=(1-w)*sst_s(:,:,lo)+w*sst_s(:,:,hi);
        end
    end
end
end

function [x,y]=geodist(lat1,lat2,lon1,lon2)
radius=6371;
deltaLon=mod(lon2-lon1+180,360)-180;
x=radius*deg2rad(deltaLon).*cosd((lat1+lat2)/2);
y=radius*deg2rad(lat2-lat1);
end
