# %% [markdown]
# # 05 · Neighborhood smoothing and event space/time normalization
# `grid_nearby_index`, `convzz`, and `spn` are checked against actual outputs of the original MATLAB implementation, including values and NaN masks.
# Real `spn` shapes come from tracked three-dimensional events; values come from the original mhw_ts field. Its physical meaning has not been independently confirmed, so colorbars use input field value rather than SST anomaly.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## `convzz`: neighborhood nanmean at ocean centers
# The center ocean mask determines whether a value is produced; no additional land mask is applied to neighbors. Longitude neighborhoods follow the original 0–360° logic.
# The plots use array indices to avoid misleading rectangular heatmap geometry for uneven longitude coordinates spanning 0/360°.
# %%
aux=matread(joinpath(ROOT,"test","fixtures","auxiliary.mat"))
near=grid_nearby_index(vec(aux["lon_aux"]),vec(aux["lat_aux"]),aux["res"])
smoothed=convzz(aux["data"],near,aux["ocean"])
@test all(near[k]==vecmat(aux["near"][k]) for k in eachindex(near))
@test float_match(smoothed,aux["smooth"])
println("Longitude coordinates: ",vec(aux["lon_aux"]))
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
# ## `spn`: both norm_flag values and all five outputs
# Daily arithmetic coordinate centers; a 6371 km planar distance approximation; one maximum radius for each full event; 100×100 polar sampling.
# `norm_flag=0` sets values outside the event boundary to zero; `norm_flag=1` retains the field. Normalized times span the first through the last occupied days. Both languages use explicit spatial extrapolation mode `none`.
# Recompute three real events and check radii, unit coordinates, daily samples, and normalized fields. NaN and zero locations must match exactly.
# %%
references=[matread(joinpath(ROOT,"test","fixtures","spn_real_$flag.mat")) for flag in 0:1]
results=Any[]
spn_errors=NamedTuple[]
@testset "Real event spn MATLAB equivalence" begin
    for (flag,f) in enumerate(references)
        actual=spn(overlap_from_mat(f["tr"]),vec(f["lon"]),vec(f["lat"]),f["anomaly"],flag-1)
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
println("Error by event and flag: ",spn_errors)
# %% [markdown]
# ## Daily spatial sampling of one event
# Plot unit x/y sampling points colored by value to show the actual circular sampling geometry. These are polar-grid nodes, not an evenly spaced Cartesian grid; matrix rows/columns are not interpreted as uniform x/y coordinates.
# The gray background indicates missing values that are not plotted. Zero values remain part of the color scale.
# %%
event_id=1
radius,snapshots,normalized,xunit,yunit=results[1]
event_tracks=overlap_from_mat(references[1]["tr"])
days=event_tracks[event_id].day
selected=unique(round.(Int,range(1,length(days);length=3)))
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
# ## Five normalized times and MATLAB residuals
# The top row shows Julia norm_flag=0 values; the bottom shows finite Julia − MATLAB residuals. NaN masks are checked separately and exactly, so missing-value discrepancies cannot be hidden in the residual plot.
# %%
reference=reshape(references[1]["normalized"],size(normalized))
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
