# %% [markdown]
# # 17 · From a published Australian heatwave track to a moving reference frame
# The [January 2013 example](https://github.com/ZijieZhaoMMHW/MHW_tracking/tree/cc36f494930b023dcdeed8f0476cd9e599877cc4/examples/AustraliaHW) contains daily mean ERA5 2 m air temperature anomalies and a global heatwave track mapped to a regional grid. This is an atmospheric example. It demonstrates how the same tracking and normalization functions work outside the ocean. In MATLAB run `example_australia`.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
include(joinpath(ROOT,"notebooks","case_plots.jl"))
include(joinpath(ROOT,"notebooks","tasman_visuals.jl"))
include(joinpath(ROOT,"examples","example_australia.jl"))
a=example_australia()
dates=Date(1982,1,1) .+ Day.(a.track.day.-1)
@test dates[1]==Date(2013,1,4) && dates[end]==Date(2013,1,16)
println("Day ",a.track.day[1]," of the full record is slice 1 here. Active cell-days ",count(a.mask))
# %% [markdown]
# ## Recover the footprint and locate the peak
# Each pair of xloc and yloc indices identifies a tracked pixel. Rebuild the mask before using its cells to sample the air anomalies. The daily score sums anomaly times cell area inside the moving mask. UTC daily anomalies use the supplied 1982–2014 seasonal climatology. Area is in square kilometers.
# %%
@test event_partition(a.replay)==[findall(vec(a.mask))]
area=[sum(a.area[a.mask[:,:,j]])/1e6 for j in eachindex(dates)]
@test all(>(0),area)
peak=a.peak
@test dates[peak]==Date(2013,1,7)
fig=Figure(size=(1010,370))
for (j,(title,values,unit)) in enumerate([("A   Footprint",area,"Million km²"),
                                        ("B   Area-integrated anomaly",a.score./1e6,"Million K km²")])
    ax=Axis(fig[1,j];title,ylabel=unit,xticks=dayticks(dates),ygridvisible=true)
    lines!(ax,eachindex(dates),values;color="#177978",linewidth=3)
    scatter!(ax,eachindex(dates),values;color="#177978",markersize=8)
    scatter!(ax,[peak],[values[peak]];color="#cd612d",markersize=16)
end
heading(fig,"Australia  /  4–16 January 2013","Orange marks the day of maximum area-integrated anomaly in both panels. The temporal midpoint is 10 January.")
emit_figure(fig,"17_australia_peak")
# %% [markdown]
# ## Compare the original field and the moving disk
# The upper panels show the tracked outline in black. The lower panels use the same dates and color scale on a disk of radius 2R centered on the daily mean coordinates. R is the largest center-to-cell distance over the entire event. The dashed circle indicates R. The 223 km buffer supplies points for interpolation near the rim. Spatial extrapolation is disabled.
# %%
geometry=polar_mesh(a.x,a.y)
fig=Figure(size=(1160,710))
for (col,j) in enumerate((1,peak,13))
    ax=Axis(fig[1,col];title=shortday(dates[j]),xlabel="Longitude (°E)",ylabel=col==1 ? "Latitude (°N)" : "")
    heatmap!(ax,a.lon,a.lat,a.anomaly[:,:,j];colormap=:balance,colorrange=(-10,10))
    contour!(ax,a.lon,a.lat,Float64.(a.mask[:,:,j]);levels=[0.5],linewidth=1.8,color=:black)
    xlims!(ax,100,165)
    ylims!(ax,-52,-8)
    disk,_=polar_panel(fig[2,col],geometry,a.daily[:,:,j];title="Day $j   ·   2R",limits=(-10,10),colormap=:balance)
    disk.xlabel="East / R"
    disk.ylabel=col==1 ? "North / R" : ""
    disk.xticks=disk.yticks=([-1,-0.5,0,0.5,1],["−2","−1","0","1","2"])
    θ=range(0,2pi;length=181)
    lines!(disk,cos.(θ)./2,sin.(θ)./2;linestyle=:dash,color=ink)
end
Colorbar(fig[1:2,4];colormap=:balance,limits=(-10,10),label="2 m air temperature anomaly (K)")
heading(fig,"From geographic coordinates to the event center","Same-day snapshots include the surrounding field. Gray lies outside the sampled disk. R = $(round(Int,a.r)) km.")
emit_figure(fig,"17_australia_moving_disk")
# %% [markdown]
# ## Does normalized time 0.25 align with the peak?
# A 13-day track spans 12 intervals. Its five equally spaced stages land exactly on days 1, 4, 7, 10 and 13. This event peaks at the second stage. Other durations may require time interpolation and other tracks can peak at any stage.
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
# Source credit goes to the original example and [ERA5](https://doi.org/10.24381/cds.adbb2d47). Contains modified Copernicus Climate Change Service information. The supplied footprint is replayed here. The example does not detect heatwaves from a climatology.
