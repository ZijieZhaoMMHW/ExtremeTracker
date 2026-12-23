using MHWTracking
lon=0:30:330; lat=-75:15:75
ocean=trues(12,11); ocean[3:5,4:7].=false
data=zeros(12,11); data[[1,2,12],9:11].=1; data[.!ocean].=NaN
window=convzz(data,grid_nearby_index(lon,lat,30),ocean)
spherical,neighbors=knn_smooth(data,lon,lat,ocean,9)
@assert isequal(spherical,convzz(data,neighbors,ocean))
println("High-latitude fractions at 0°E, 75°N ",(window[1,end],spherical[1,end]))
