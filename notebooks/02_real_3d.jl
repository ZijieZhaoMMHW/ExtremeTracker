# %% [markdown]
# # 02 · Track 731 days of surface heatwaves
#
# Count persistent events in a 400 × 160 × 731 field, then follow one event through time. The record has no supplied calendar origin, so the horizontal time axes use day numbers.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## 2. Read the field and coordinates
#
# The files at the repository root use longitude × latitude × day order. For this field, only finite positive values indicate a heatwave. NaN, zero and negative values are inactive. The resulting mask contains **1,823,266 active cell-days**.
# %%
folder = get(ENV,"MHW_DATA_DIR",ROOT)
raw = matread(joinpath(folder,"mhw_ts.mat"))["mhw_ts"]
grid = matread(joinpath(folder,"lonlatoi.mat"))
lon, lat = vec(grid["lon_used"]), vec(grid["lat_used"])
mask = isfinite.(raw) .& (raw .> 0)
@test size(mask) == (400,160,731) && count(mask) == 1_823_266
raw = nothing
GC.gc()
# %% [markdown]
# ## 3. Track daily patches
#
# Keep initial patches of at least four cells and link days when overlap reaches 50% of the smaller patch. This benchmark preserves periodic longitude on a regional crop. For an isolated crop use the inactive margins in example 12. The five-day filter retains **4,277 events**.
# %%
tracks, audit = track_mhw_3d(mask,lon,lat,4;return_audit=true)
@test length(tracks)==4277 && all(iszero,audit[:,3:6])
println(length(tracks)," events, peak ",maximum(audit[:,7])," active before filtering")
# %% [markdown]
# ## 4. Map occurrence and plot daily coverage
#
# Divide each cell’s active days by 731. The right panel counts active input cells before filtering. A day with many cells may contain just a few large events.
# %%
frequency=dropdims(sum(mask;dims=3);dims=3)./size(mask,3)
daily=[count(@view mask[:,:,day]) for day in axes(mask,3)]
fig=Figure(size=(1150,355))
ax=Axis(fig[1,1],title="(a) MHW occurrence")
geographic!(ax,90:20:170,-50:10:-30)
hm=heatmap!(ax,lon,lat,frequency;colormap=:viridis,colorrange=(0,maximum(frequency)))
Colorbar(fig[1,2],hm,label="Fraction of days")
ax2=Axis(fig[1,3],title="(b) Daily coverage",xlabel="Day index",ylabel="Grid cells")
gridlines!(ax2)
lines!(ax2,1:length(daily),daily,color=:royalblue,linewidth=2.8)
emit_figure(fig,"02_real_occurrence")
# %% [markdown]
# ## 5. Compare duration with cumulative coverage
#
# Count occupied dates for each track. Sum its daily footprint sizes to obtain cell-days. Logarithmic vertical scales keep rare long events visible.
# %%
duration=length.(getproperty.(tracks,:day))
coverage=[sum(length,t.xloc) for t in tracks]
fig=Figure(size=(1050,410))
ax=Axis(fig[1,1],title="(a) Event duration",xlabel="Occupied days",ylabel="Events",yscale=log10)
gridlines!(ax)
hist!(ax,duration;bins=collect(4.5:1:maximum(duration)+0.5),color=:royalblue)
ax2=Axis(fig[1,2],title="(b) Cumulative coverage",xlabel="Occupied days",ylabel="Cell-days",yscale=log10)
gridlines!(ax2)
scatter!(ax2,duration,coverage;markersize=5,color=(:darkorange,0.4))
emit_figure(fig,"02_real_event_statistics")
# %% [markdown]
# ## 6. Choose a track and follow its footprint
#
# Among events lasting 7–30 days, select the one with the most cell-days. Pair longitude and latitude indices element by element. Gray shows all active cells, red shows the selected track. The curve below counts only its cells.
# %%
candidates=findall(t->7<=length(t.day)<=30,tracks)
event_id=candidates[argmax(coverage[candidates])]
event=tracks[event_id]
println("Event #",event_id," | days ",first(event.day),"–",last(event.day),
    " | cell-days ",coverage[event_id]," | split days ",event.split_day)
chosen=unique(round.(Int,range(1,length(event.day);length=4)))
fig=Figure(size=(1150,750))
for (p,j) in enumerate(chosen)
    ax=Axis(fig[cld(p,2),mod1(p,2)],title=panel(p,"Day $(event.day[j])"))
    geographic!(ax,90:20:170,-50:10:-30;row=cld(p,2),col=mod1(p,2),nrows=2)
    heatmap!(ax,lon,lat,Float32.(mask[:,:,event.day[j]]);colormap=[:white,:lightgray],colorrange=(0,1))
    scatter!(ax,lon[Int.(event.xloc[j])],lat[Int.(event.yloc[j])];color=:crimson,markersize=3)
end
ax=Axis(fig[3,1:2],title="(e) Size of event $event_id",xlabel="Day index",ylabel="Grid cells")
gridlines!(ax)
lines!(ax,event.day,length.(event.xloc);color=:crimson,linewidth=2.8)
scatter!(ax,event.day,length.(event.xloc);color=:crimson,markersize=6)
emit_figure(fig,"02_real_event_evolution")
# %% [markdown]
# ## 7. Check the complete event records
#
# If the large reference in `validation/results` is available, verify every track field. The reference is optional. The checks above also work with the bundled input alone.
# %%
reference=joinpath(ROOT,"validation","results","matlab_real_positive.mat")
if isfile(reference)
    expected=overlap_from_mat(matread(reference)["tracks"])
    @test strict_overlap_equal(tracks,expected)
    @test partition_equal(tracks,expected,size(mask))
    println("Full MATLAB reference: all seven fields and memberships exactly match.")
else
    println("NOT RUN: full MATLAB reference unavailable; see docs/validation_report.md for the recorded run.")
end
# %% [markdown]
# ## What to look for
#
# Event 2,204 spans days 379–405 and covers 7,607 cell-days. The peak of 130 simultaneous tracks comes from column 7 of the daily audit, before the duration filter. Compare this with the number of active cells on the same day. The two quantities measure different aspects of the field.
