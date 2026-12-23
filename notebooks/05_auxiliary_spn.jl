# %% [markdown]
# # 05 · What changes when the sampling disk follows an event?
#
# First check local smoothing on a small grid. Then normalize three surface tracks from the 731-day record. The input field has no confirmed physical units, so the disk colors show field values.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## 2. Read the fixed grid and average nearby values
#
# A 2° half-width reaches across 0° longitude. The ocean mask selects the centers to evaluate. Missing neighbors are omitted. At 0°, 0°, five finite values yield a mean of 7. The original longitudes are irregularly spaced, so the maps use indices.
# %%
aux=matread(joinpath(ROOT,"test","fixtures","auxiliary.mat"))
near=grid_nearby_index(vec(aux["lon_aux"]),vec(aux["lat_aux"]),aux["res"])
smoothed=convzz(aux["data"],near,aux["ocean"])
@test all(near[k]==vecmat(aux["near"][k]) for k in eachindex(near))
@test float_match(smoothed,aux["smooth"])
println("Longitude coordinates: ",vec(aux["lon_aux"]))
println(smoothed[1,2])
# %% [markdown]
# ## 3. Plot the input, ocean mask and local mean
#
# Compare the missing cells with the land center in the middle panel. A missing observation can still have a finite local mean if neighboring values are available.
# %%
fig=Figure(size=(1070,370))
for (c,(name,field)) in enumerate([("Input field",aux["data"]),("Ocean mask",aux["ocean"]),("Local mean",smoothed)])
    ax=Axis(fig[1,c],title=panel(c,name),xlabel="Longitude index",ylabel="Latitude index",
        xticks=axes(field,1),yticks=axes(field,2))
    outside!(ax,1,c,1)
    hm=heatmap!(ax,field;colormap=:viridis,nan_color=:lightgray)
    if c==2
        Colorbar(fig[2,c],hm;vertical=false,ticks=([0,1],["Land","Ocean"]))
    else
        Colorbar(fig[2,c],hm;vertical=false,ticks=c==1 ? (4:4:16) : (8:2:16))
    end
end
emit_figure(fig,"05_smoothing")
# %% [markdown]
# ## 4. Read the three real tracks and normalize them twice
#
# Use the original field in the real track files for this independent calculation. Flag 0 fills the exterior of the daily footprint with zero. Flag 1 keeps surrounding values. Use a 100 × 100 polar grid with no extrapolation. Verify radii, daily fields, disk coordinates and normalized stages against the stored references.
# %%
references=[matread(joinpath(ROOT,"test","fixtures","spn_real_$flag.mat")) for flag in 0:1]
results=Any[]
spn_errors=NamedTuple[]
@testset "Real event spn MATLAB equivalence" begin
    for (flag,f) in enumerate(references)
        actual=spn(overlap_from_mat(f["tr"]),vec(f["lon"]),vec(f["lat"]),f["anomaly"],flag-1;radius_factor=1,res=100,extrap_method=:none)
        push!(results,actual)
        radius,snapshots,normalized,x,y=actual
        @test isapprox(radius,vecmat(f["radius"]);atol=1e-10,rtol=1e-12)
        @test float_match(x,f["xunit"];atol=2e-15)
        @test float_match(y,f["yunit"];atol=2e-15)
        for i in eachindex(snapshots)
            reference=f["snapshots"][i]
            @test float_match(snapshots[i],reference)
            err=field_error(snapshots[i],reference)
            @test err.nan_mismatch==0 && err.zero_mismatch==0
            push!(spn_errors,(flag=flag-1,event=i,err...))
        end
        @test float_match(normalized,reshape(f["normalized"],size(normalized)))
    end
end
println(round.(results[1][1];digits=2))
# %% [markdown]
# ## 5. Plot three dates of the first track
#
# The radii are 103.02, 138.90 and 287.40 km. Plot finite values at the actual polar coordinates for the first track. The upper row includes the imposed zeros. Gray denotes unavailable samples. The color limits are shared.
# %%
event_id=1
radius,snapshots,normalized,xunit,yunit=results[1]
event_tracks=overlap_from_mat(references[1]["tr"])
days=event_tracks[event_id].day
selected=[1,cld(length(days)+1,2),length(days)]
finite_values=vcat([vec(snapshots[event_id][isfinite.(snapshots[event_id])]) for (_,snapshots,_,_,_) in results]...)
limits=extrema(finite_values)
fig=Figure(size=(1100,775))
for flag in 0:1, (c,j) in enumerate(selected)
    field=results[flag+1][2][event_id][:,:,j]; finite=isfinite.(field)
    ax=Axis(fig[flag+1,c],title=panel(3flag+c,"Day $(days[j])"),aspect=DataAspect())
    disk_axes!(ax;row=flag+1,col=c,nrows=2)
    ax.ylabel=flag==0 ? "Event only   y / R" : "Full field   y / R"
    ax.backgroundcolor=:lightgray
    scatter!(ax,xunit[finite],yunit[finite];color=field[finite],colormap=:viridis,colorrange=limits,markersize=3)
    xlims!(ax,-1.03,1.03); ylims!(ax,-1.03,1.03)
end
Colorbar(fig[:,4];colormap=:viridis,limits,label="Field value")
emit_figure(fig,"05_spn_spatial")
# %% [markdown]
# ## 6. Check all five stages against the saved fields
#
# Compare the event-only fields with the stored reference. The upper row shows each stage. The lower row shows finite differences on a scale of 10⁻¹⁴. Floating-point rounding can create small differences. Check missing and zero locations separately.
# %%
reference=reshape(references[1]["normalized"],size(normalized))
@test isnan.(normalized)==isnan.(reference) && (normalized.==0)==(reference.==0)
fig=Figure(size=(1350,614))
for j in 1:5
    actual=normalized[:,:,j,event_id,1]; expected=reference[:,:,j,event_id,1]
    finite=isfinite.(actual); both=finite.&isfinite.(expected)
    ax=Axis(fig[1,j],title=panel(j,"t = $((j-1)/4)"),aspect=DataAspect())
    disk_axes!(ax;row=1,col=j,nrows=2)
    ax.backgroundcolor=:lightgray
    scatter!(ax,xunit[finite],yunit[finite];color=actual[finite],colormap=:viridis,colorrange=limits,markersize=2.5)
    ax2=Axis(fig[2,j],title=panel(j+5,"Residual"),aspect=DataAspect())
    disk_axes!(ax2;row=2,col=j,nrows=2)
    ax2.backgroundcolor=:lightgray
    scatter!(ax2,xunit[both],yunit[both];color=actual[both].-expected[both],colormap=:balance,colorrange=(-1e-14,1e-14),markersize=2.5)
    xlims!(ax,-1.03,1.03); ylims!(ax,-1.03,1.03)
    xlims!(ax2,-1.03,1.03); ylims!(ax2,-1.03,1.03)
end
Colorbar(fig[1,6];colormap=:viridis,limits,label="Field value")
Colorbar(fig[2,6];colormap=:balance,limits=(-1e-14,1e-14),ticks=([-1e-14,0,1e-14],["−1","0","1"]),label="Residual (10⁻¹⁴)")
emit_figure(fig,"05_spn_normalized_and_residual")
# %% [markdown]
# ## What to look for
#
# The first track spans six days. Its normalized midpoint averages days 3 and 4. A zero introduced by the boundary rule has a different interpretation from an unavailable sample. Example 12 changes the interpolation buffer while keeping the sampled disk fixed.
