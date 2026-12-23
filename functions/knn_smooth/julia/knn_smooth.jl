"""
    knn_smooth(data, lon, lat, ocean, k) -> smoothed, neighbors

Choose up to k wet centers by spherical distance, including the target.
Quantize haversines to 1e-12 and break ties by one-based linear index.
Ignore NaNs after selection. Reuse the neighbor table with convzz.
"""
function knn_smooth(data::AbstractMatrix,lon,lat,ocean,k::Integer)
    size(data)==size(ocean)==(length(lon),length(lat)) || throw(DimensionMismatch("incompatible grids"))
    k>0 && all(isfinite,lon) && all(y->-90<=y<=90,lat) || throw(ArgumentError("invalid k or coordinates"))
    all(x->x==0 || x==1,ocean) || throw(ArgumentError("expected binary ocean mask"))
    wet=findall(!iszero,vec(ocean))
    table=[Int[] for i=1:size(data,1), j=1:size(data,2)]
    x=Float64.(lon[mod1.(wet,size(data,1))])
    y=Float64.(lat[fld.(wet.-1,size(data,1)).+1])
    ranks=zeros(Int,length(wet))
    for i in eachindex(wet)
        for j in eachindex(wet)
            h=sind((y[j]-y[i])/2)^2+cosd(y[i])*cosd(y[j])*sind((x[j]-x[i])/2)^2
            ranks[j]=floor(Int,1e12*h+0.5)
        end
        ranks[i]=-1
        table[wet[i]]=wet[partialsortperm(ranks,1:min(k,length(wet)))]
    end
    convzz(data,table,ocean),table
end
