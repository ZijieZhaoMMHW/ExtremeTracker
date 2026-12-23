# %% [markdown]
# # 07 · The 2015–2016 Tasman Sea marine heatwave
#
# Follow one supplied event for 230 days, then compare its SST anomaly inside the daily boundary and across the surrounding ocean. This reproduces the [original example](https://github.com/ZijieZhaoMMHW/MHW_tracking/blob/main/example.md). First run `python3 examples/fetch_tasman.py` in a terminal or set `MHW_TASMAN_DATA_DIR` to a directory containing all five MAT files.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
using Dates, Base64
include(joinpath(ROOT,"notebooks","tasman_visuals.jl"));
# %% [markdown]
# ## 2. Read the track, coordinates and SST anomalies
#
# The longitude × latitude × day array contains 400 × 160 × 230 values. Track days count from 1 January 1982. Slice 1 corresponds to absolute day 12,329. Keep that offset when selecting temperatures.
# %%
folder = get(ENV,"MHW_TASMAN_DATA_DIR",joinpath(ROOT,"data","tasman_sea"))
tracks = load_matlab_tracks(joinpath(folder,"tracks_tas.mat"))
track = only(tracks)
coords = matread(joinpath(folder,"lonlat_used.mat"))
lon, lat = vec(coords["lon_used"]), vec(coords["lat_used"])
anomaly = matread(joinpath(folder,"data_anom.mat"))["data_anom"]
dates = Date(1982,1,1) .+ Day.(track.day .- 1)
@test size(anomaly)==(400,160,230) && all(diff(track.day).==1)
@test dates[[1,end]]==[Date(2015,10,3), Date(2016,5,19)]
println(first(dates)," to ",last(dates),", ",length(track.split_day)," split records")
# %% [markdown]
# ## 3. Plot the daily footprint and mean SST anomaly
#
# Pair the longitude and latitude indices for each day. Count the occupied cells and average the finite SST anomalies at those positions. The vertical lines mark the 38 recorded splits. Grid cells have different areas, so both statistics here are unweighted.
# %%
daily_size=length.(track.xloc)
mean_sst=[mean(filter(isfinite,[anomaly[Int(x),Int(y),j] for (x,y) in zip(track.xloc[j],track.yloc[j])])) for j in 1:230]
persistent_missing=dropdims(all(isnan,anomaly;dims=3);dims=3)
chosen=[1,77,154,230]
marks=[1,62,124,186,230]
ticks=(marks,Dates.format.(dates[marks],"d u"))
fig=Figure(size=(1150,370))
ax=Axis(fig[1,1],title="(a) Event size",ylabel="Grid cells",xticks=ticks)
gridlines!(ax)
lines!(ax,1:230,daily_size;color="#0072BD",linewidth=3)
vlines!(ax,track.split_day.-first(track.day).+1;color=(:gray30,0.18),linewidth=1)
ax2=Axis(fig[1,2],title="(b) Mean SST anomaly",ylabel="SST anomaly (°C)",xticks=ticks)
gridlines!(ax2)
lines!(ax2,1:230,mean_sst;color="#D95319",linewidth=3)
emit_figure(fig,"07_tasman_history")
# %% [markdown]
# ## 4. Locate the event on four dates
#
# Plot the original SST anomalies on days 1, 77, 154 and 230. The black outline follows the supplied footprint. Gray marks missing observations. The separate global wet mask belongs to a different grid.
# %%
footprint = falses(size(anomaly))
for j in 1:230
    pixels = CartesianIndex.(Int.(track.xloc[j]),Int.(track.yloc[j]))
    view(footprint,:,:,j)[pixels] .= true
end
fig=Figure(size=(1200,565))
for (p,j) in enumerate(chosen)
    ax=Axis(fig[cld(p,2),mod1(p,2)],title=panel(p,Dates.format(dates[j],"d u yyyy")),aspect=DataAspect())
    geographic!(ax,90:20:170,-50:10:-30;row=cld(p,2),col=mod1(p,2),nrows=2)
    heatmap!(ax,lon,lat,anomaly[:,:,j];colormap=:balance,colorrange=(-5,5),nan_color=:lightgray)
    contour!(ax,lon,lat,Float32.(persistent_missing);levels=[0.5],color=:black,linewidth=1)
    contour!(ax,lon,lat,Float32.(footprint[:,:,j]);levels=[0.5],color=:black,linewidth=1.5)
end
Colorbar(fig[:,3];colormap=:balance,limits=(-5,5),label="SST anomaly (°C)")
emit_figure(fig,"07_tasman_geographic")
# %% [markdown]
# ## 5. Normalize all 230 days with both boundary rules
#
# Call `spn` twice with the original coordinates, a radius factor of one and 100 samples along each polar axis. Flag 0 sets values outside the boundary to zero. Flag 1 keeps the surrounding ocean. Both calls disable spatial extrapolation and give a lifetime radius of **3,433.24 km**.
# %%
tasman_results = [spn(tracks,lon,lat,anomaly,flag;
    radius_factor=1, res=100, extrap_method=:none) for flag in 0:1]
radius, daily, stages, x, y = tasman_results[1]
@test radius == tasman_results[2][1]
@test size(only(daily)) == (100,100,230)
@test size(stages) == (100,100,5,1,1)
@printf("R = %.2f km\n",only(radius))
# %% [markdown]
# ## 6. Compare the moving disks on the same dates
#
# Use the returned x and y coordinates. Rows of the array represent radius and columns represent angle. The center moves each day while R stays fixed. Both rows use 0–5 °C for display. The arrays retain values outside this range.
# %%
geometry = polar_mesh(x,y)
fig=Figure(size=(1300,705))
for flag in 0:1, (c,j) in enumerate(chosen)
    field = only(tasman_results[flag+1][2])[:,:,j]
    disk = Axis(fig[flag+1,c],title=panel(4flag+c,Dates.format(dates[j],"d u yyyy")),aspect=DataAspect())
    disk_axes!(disk)
    mesh!(disk,geometry...;color=vec(field),colormap=:thermal,colorrange=(0,5),
        nan_color=:lightgray,shading=NoShading,rasterize=1)
    outside!(disk,flag+1,c,2)
    disk.ylabel=flag==0 ? "Event only   y / R" : "Full field   y / R"
end
Colorbar(fig[:,5];colormap=:thermal,limits=(0,5),label="SST anomaly (°C)",ticks=0:1:5)
emit_figure(fig,"07_tasman_spatial_flags")
# %% [markdown]
# ## 7. Compare the five lifetime stages
#
# The positions are 1, 58.25, 115.5, 172.75 and 230. The middle field averages days 115 and 116. Check the endpoints before comparing the disks. Across the five stages, flag 0 gives 40,708 exact zeros and flag 1 gives none. Sample counts on a polar grid cannot be interpreted as areas.
# %%
for (_,snapshots,f,_,_) in tasman_results
    @test isequal(f[:,:,1,1,1],only(snapshots)[:,:,1])
    @test isequal(f[:,:,5,1,1],only(snapshots)[:,:,end])
    println(count(iszero,f)," zeros")
end
fig=Figure(size=(1430,625))
for flag in 0:1, j in 1:5
    field = tasman_results[flag+1][3][:,:,j,1,1]
    disk = Axis(fig[flag+1,j],title=panel(5flag+j,"t = $((j-1)/4)"),aspect=DataAspect())
    disk_axes!(disk)
    mesh!(disk,geometry...;color=vec(field),colormap=:thermal,colorrange=(0,5),
        nan_color=:lightgray,shading=NoShading,rasterize=1)
    outside!(disk,flag+1,j,2)
    disk.ylabel=flag==0 ? "Event only   y / R" : "Full field   y / R"
end
Colorbar(fig[:,6];colormap=:thermal,limits=(0,5),label="SST anomaly (°C)",ticks=0:1:5)
emit_figure(fig,"07_tasman_normalized_time")
# %% [markdown]
# ## 8. Check the saved reference fields
#
# This optional check needs the large local reference files described in the validation guide. Compare both daily arrays, all five stages, the disk coordinates and the missing and zero masks. A clean clone skips this check and still produces the figures.
# %%
tasman_errors=NamedTuple[]
for flag in 0:1
    path=joinpath(ROOT,"validation","results","matlab_tasman_spn_$flag.mat")
    if !isfile(path)
        println("NOT RUN: full MATLAB reference for norm_flag=$flag is absent")
        continue
    end
    f=matread(path); actual=tasman_results[flag+1]
    @test isapprox(actual[1],vecmat(f["radius"]);atol=1e-10,rtol=1e-12)
    fields=(("daily",actual[2][1],only(vec(f["snapshots"]))),
        ("time-normalized",actual[3],reshape(f["normalized"],100,100,5,1,1)),
        ("unit x",actual[4],f["xunit"]),("unit y",actual[5],f["yunit"]))
    for (name,a,b) in fields
        @test float_match(a,b)
        err=field_error(a,b)
        @test err.nan_mismatch==0 && err.zero_mismatch==0
        push!(tasman_errors,(flag=flag,field=name,err...))
    end
end
if !isempty(tasman_errors)
    println("Maximum absolute difference ",maximum(e.max_abs for e in tasman_errors))
    println("Missing and zero masks matched in all checked fields.")
end
# %% [markdown]
# ## 9. Reproduce the separate global smoothing example
#
# The final two files contain a 144 × 72 snapshot and ocean mask on a 2.5° grid. Treat nonmissing values as presence, exclude land, average within ±2.5° and apply a threshold of 0.5. Display land in gray.
# %%
raw_snap=matread(joinpath(folder,"snaps.mat"))["snaps"]
ocean=matread(joinpath(folder,"ocean_idx.mat"))["ocean_idx"]
global_lon=collect(1.25:2.5:360); global_lat=collect(-88.75:2.5:90)
binary=Float64.(.!isnan.(raw_snap)); binary[.!ocean].=NaN
near=grid_nearby_index(global_lon,global_lat,2.5)
fraction=convzz(binary,near,ocean)
smoothed=Float64.(fraction.>=0.5)
path=joinpath(ROOT,"validation","results","matlab_tasman_smoothing.mat")
if isfile(path)
    f=matread(path)
    @test all(near[k]==vecmat(f["near"][k]) for k in eachindex(near))
    @test float_match(fraction,f["fraction"])
    @test smoothed==f["smoothed"]
    println("Original global smoothing: neighbor order, numeric field and threshold mask match MATLAB.")
else
    println("NOT RUN: original global smoothing MATLAB reference absent")
end
fig=Figure(size=(1350,290))
for (c,(name,field)) in enumerate((("Raw presence",binary),("5° mean",fraction),("Threshold ≥0.5",smoothed)))
    shown=copy(field); shown[.!ocean].=NaN
    ax=Axis(fig[1,c],title=panel(c,name),aspect=DataAspect())
    geographic!(ax,60:60:300,-60:30:60;col=c)
    heatmap!(ax,global_lon,global_lat,shown;colormap=[:white,:royalblue],colorrange=(0,1),nan_color=:lightgray)
end
Colorbar(fig[1,4];colormap=[:white,:royalblue],limits=(0,1),label="Fraction")
emit_figure(fig,"07_original_global_smoothing")
# %% [markdown]
# ## 10. Follow the event between snapshots
#
# Open the same three 230-frame animations at two frames per second. They show the geographic footprint, the event-only disk and the full field. The files ship with the repository.
# %%
tasman = (;track,lon,lat,anomaly)
animations=joinpath(ROOT,"notebooks","animations"); mkpath(animations)
for (name,flag) in (("07_tasman_event",nothing),("07_tasman_norm0",0),("07_tasman_norm1",1))
    path=joinpath(animations,name*".gif")
    if get(ENV,"MHW_TASMAN_RENDER_GIFS","0")=="1" || !isfile(path)
        println("Rendering ",name," · all 230 frames"); flush(stdout)
        result=flag===nothing ? nothing : tasman_results[flag+1]
        record_tasman_gif(tasman,dates,persistent_missing,geometry,result,flag,path)
    end
    println(basename(path))
end
# %% [markdown]
# ## What to look for
#
# The mean SST anomaly inside the event peaks on 31 December 2015. The footprint reaches its maximum of 7,947 grid cells a week later, on 7 January 2016. The tracked boundary can change rapidly while the sampling radius stays constant.
#
# [Event](animations/07_tasman_event.gif) · [Footprint](animations/07_tasman_norm0.gif) · [Surrounding field](animations/07_tasman_norm1.gif)
