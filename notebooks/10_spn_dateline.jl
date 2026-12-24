# %% [markdown]
# # 10 · How much of the sampling disk has data?
#
# The three-day synthetic footprint runs from 358°E to 1°E. Longitude must be unwrapped around the occupied cells before averaging. The input field has no physical units.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## 2. Read the synthetic track and field
#
# Use the stored index pairs and coordinate vectors in their original order.
# %%
f=matread(joinpath(ROOT,"test","fixtures","spn_options.mat"))
tracks=overlap_from_mat(f["tr"])
lon=vec(f["lon"]); lat=vec(f["lat"]);
# %% [markdown]
# ## 3. Change the source region and keep the sampling radius fixed
#
# Call `spn` at a resolution of 27 with and without a 225 km interpolation buffer. The lifetime radius is 208.14 km. Both runs sample to 1.2 R, or 249.77 km, without spatial extrapolation.
# %%
r,daily,n,x,y=spn(tracks,lon,lat,f["data"],1;radius_factor=1.2,res=27,buffer_km=225)
@test float_match(only(daily),only(f["daily"]))
@test float_match(n,reshape(f["normalized"],size(n)))
@test isequal(n[:,:,1,1,1],daily[1][:,:,1])
@test isequal(n[:,:,5,1,1],daily[1][:,:,end])
println("Lifetime radius in km ",only(r)," • sampling radius ",1.2*only(r))
plain=spn(tracks,lon,lat,f["data"],1;radius_factor=1.2,res=27)
@test plain[1]==r && plain[4]==x && plain[5]==y
println(count(isfinite,plain[3])," and ",count(isfinite,n))
# %% [markdown]
# ## 4. Compare the start, midpoint and end
#
# Plot finite samples at the returned polar coordinates. An uncolored location has no interpolation support. Use the same scale for both rows.
# %%
fig=Figure(size=(1000,720))
for (j,resampled) in enumerate((plain[3],n)), (k,t) in enumerate((1,3,5))
    a=resampled[:,:,t,1,1]; ok=isfinite.(a)
    ax=Axis(fig[j,k],title=panel(3(j-1)+k,"$(j==1 ? 0 : 225) km, t = $((t-1)/4)"),aspect=DataAspect())
    disk_axes!(ax;row=j,col=k,nrows=2)
    ax.xlabel="x / disk radius"; ax.ylabel="y / disk radius"
    scatter!(ax,x[ok],y[ok];color=a[ok],colormap=:balance,colorrange=(-1,1),markersize=6)
    xlims!(ax,-1.05,1.05); ylims!(ax,-1.05,1.05)
end
Colorbar(fig[:,4];limits=(-1,1),colormap=:balance,label="Field value")
emit_figure(fig,"10_spn_dateline")
# %% [markdown]
# ## What to look for
#
# Across all five stages the finite sample count rises from 2,503 to 3,237. The 734 additional samples come from a wider search for source data. The disk itself stays the same size.
