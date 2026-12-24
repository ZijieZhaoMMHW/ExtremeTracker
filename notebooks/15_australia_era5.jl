# %% [markdown]
# # 15 · When does the Australian heatwave peak?
#
# Use a [published atmospheric heatwave track](https://github.com/ZijieZhaoMMHW/MHW_tracking/tree/cc36f494930b023dcdeed8f0476cd9e599877cc4/examples/AustraliaHW) and ERA5 daily 2 m air temperature anomalies from 4–16 January 2013. Compare the geographic footprint with the same field in a moving reference frame.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
include(joinpath(ROOT,"notebooks","case_plots.jl"))
include(joinpath(ROOT,"notebooks","tasman_visuals.jl"))
# %% [markdown]
# ## 2. Read the supplied track and regional temperature field
#
# Calendar days count from 1 January 1982. Slice 1 of this regional field corresponds to the first day of the supplied track. Only dates and cell pairs are supplied, so leave the origin and split history unspecified.
# %%
f = matread(joinpath(ROOT, "data", "cases", "australia_2013.mat"))
lon, lat = vec(f["lon_used"]), vec(f["lat_used"])
area, anomaly, s = f["area_used"], f["data_anom"], f["tracks"]
# This public excerpt supplies day and coordinates only. Zero denotes
# unavailable origin metadata. No split history is inferred.
coords(c) = [Float64.(vec(p)) for p in vec(c)]
track = Track3D(Int.(vec(s["day"])), coords(s["xloc"]), coords(s["yloc"]),
                0, 0, Int[], Int[])
dates = Date(1982,1,1) .+ Day.(track.day .- 1)
@test dates[[1,end]]==[Date(2013,1,4),Date(2013,1,16)]
# %% [markdown]
# ## 3. Rebuild the daily footprints and find the peak
#
# Pair the two index lists on each date. Sum the temperature anomaly times the area of each occupied cell in K km². The maximum is sensitive to both temperature and footprint size. Verify that the footprint forms one connected event.
# %%
mask = falses(size(anomaly))
score = zeros(length(track.day))
for j in eachindex(track.day)
    pixels = CartesianIndex.(Int.(track.xloc[j]), Int.(track.yloc[j]))
    view(mask,:,:,j)[pixels] .= true
    score[j] = sum(view(anomaly,:,:,j)[pixels] .* area[pixels])
end
replay, _ = track_mhw_3d_connected(mask)
@assert event_partition(replay) == [findall(vec(mask))]
peak = argmax(score)
println(dates[peak])
# %% [markdown]
# ## 4. Plot the daily area and integrated anomaly
#
# Mark the maximum integrated anomaly in orange on both curves. The peak occurs on day 4, 7 January.
# %%
@test event_partition(replay)==[findall(vec(mask))]
extent=[sum(area[mask[:,:,j]])/1e6 for j in eachindex(dates)]
@test all(>(0),extent)
@test dates[peak]==Date(2013,1,7)
fig=Figure(size=(1050,370))
for (j,(title,values,unit)) in enumerate([("(a) Heatwave area",extent,"Million km²"),
                                        ("(b) Area-integrated anomaly",score./1e6,"Million K km²")])
    ax=Axis(fig[1,j];title,ylabel=unit,xticks=dayticks(dates),xgridvisible=true,ygridvisible=true)
    lines!(ax,eachindex(dates),values;color="#0072BD",linewidth=3)
    scatter!(ax,eachindex(dates),values;color="#0072BD",markersize=10)
    scatter!(ax,[peak],[values[peak]];color="#D95319",markersize=16)
end
emit_figure(fig,"15_australia_peak")
# %% [markdown]
# ## 5. Normalize the surrounding field
#
# Use flag 1, a disk radius of 2 R, resolution 50 and a 223 km source buffer. Disable extrapolation. The radius R is 1,988.34 km. The five stages land exactly on days 1, 4, 7, 10 and 13.
# %%
radii, snapshots, norm, x, y = spn([track], lon, lat, anomaly, 1;
    radius_factor=2, res=50, extrap_method=:none, buffer_km=223)
r, daily, stages = only(radii), only(snapshots), norm[:,:,:,1,1]
@assert isequal(stages, daily[:,:,1:3:end])
a = (;lon,lat,anomaly,mask,replay,r,daily,stages,x,y)
@printf("R = %.2f km\n",r)
# %% [markdown]
# ## 6. Compare onset, peak and end
#
# The upper panels use the original coordinates and the black event outline. Plot the lower panels with the returned polar coordinates scaled to 2 R. The dashed circle marks one R. All panels share the same color scale.
# %%
geometry=polar_mesh(a.x,a.y)
fig=Figure(size=(1170,700))
for (col,j) in enumerate((1,peak,13))
    ax=Axis(fig[1,col];title=panel(col,Dates.format(dates[j],"d u yyyy")),xlabel="Longitude (°E)",ylabel=col==1 ? "Latitude (°N)" : "")
    geographic!(ax,110:15:155,-50:10:-10;col)
    heatmap!(ax,a.lon,a.lat,a.anomaly[:,:,j];colormap=:balance,colorrange=(-10,10))
    contour!(ax,a.lon,a.lat,Float64.(a.mask[:,:,j]);levels=[0.5],linewidth=1.8,color=:black)
    xlims!(ax,100,165)
    ylims!(ax,-52,-8)
    disk=Axis(fig[2,col];title=panel(col+3,("Onset","Peak","End")[col]),aspect=DataAspect())
    mesh!(disk,geometry...;color=vec(daily[:,:,j]),colormap=:balance,colorrange=(-10,10),
        nan_color=:lightgray,shading=NoShading,rasterize=1)
    outside!(disk,1,col,1)
    disk.xlabel="East / R"
    disk.ylabel=col==1 ? "North / R" : ""
    disk.xticks=disk.yticks=([-1,0,1],["−2","0","2"])
    θ=range(0,2pi;length=181)
    lines!(disk,cos.(θ)./2,sin.(θ)./2;linestyle=:dash,color=ink)
end
Colorbar(fig[1:2,4];colormap=:balance,limits=(-10,10),label="2 m air anomaly (K)")
emit_figure(fig,"15_australia_moving_disk")
# %% [markdown]
# ## 7. Check the timing and sampled fields
#
# Compare the reconstructed track, daily snapshots, normalized fields and radius with the stored reference. The second stage must reproduce the actual peak day.
# %%
@test isequal(a.stages,a.daily[:,:,1:3:end])
@test isequal(a.stages[:,:,2],a.daily[:,:,peak])
ref=refcase("australia")
@test strict_indexed_equal(a.replay,indexed_from_mat(ref["replay"],3))
@test float_match(a.daily,ref["daily"]) && float_match(a.stages,ref["stages"])
@test isapprox(a.r,ref["r"];rtol=1e-12)
println("Daily MATLAB difference in K ",field_error(a.daily,ref["daily"]))
println("Five-stage MATLAB difference in K ",field_error(a.stages,ref["stages"]))
# %% [markdown]
# ## What to look for
#
# The integrated anomaly peaks one quarter of the way through the event. A composite using only the middle day would miss the maximum in this case.
