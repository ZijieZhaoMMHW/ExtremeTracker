# %% [markdown]
# # 12 · Normalizing a footprint that straddles 0° longitude
# A three-day test event spans 358°E to 1°E. Unwrap longitude around the first occupied cell before averaging. The input field is synthetic and has no physical units.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
f=matread(joinpath(ROOT,"test","fixtures","spn_options.mat"))
tracks=overlap_from_mat(f["tr"])
lon=vec(f["lon"]); lat=vec(f["lat"])
r,daily,n,x,y=spn(tracks,lon,lat,f["data"],1;radius_factor=1.2,res=27,buffer_km=225)
@test float_match(only(daily),only(f["daily"]))
@test float_match(n,reshape(f["normalized"],size(n)))
@test isequal(n[:,:,1,1,1],daily[1][:,:,1])
@test isequal(n[:,:,5,1,1],daily[1][:,:,end])
println("Lifetime radius in km ",only(r)," • sampling radius ",1.2*only(r))
# %% [markdown]
# ## Separate the interpolation buffer from the sampled radius
# Both rows sample the same disk. The lower row uses an extra 225 km of source points. The gray background marks locations without a finite interpolated sample. No spatial extrapolation is used.
# %%
plain=spn(tracks,lon,lat,f["data"],1;radius_factor=1.2,res=27)
fig=Figure(size=(1000,650))
for (j,resampled) in enumerate((plain[3],n)), (k,t) in enumerate((1,3,5))
    a=resampled[:,:,t,1,1]; ok=isfinite.(a)
    ax=Axis(fig[j,k],title="$(j==1 ? 0 : 225) km buffer · t = $((t-1)/4)",aspect=DataAspect(),backgroundcolor=:gray90,xlabel="x / disk radius",ylabel="y / disk radius")
    scatter!(ax,x[ok],y[ok];color=a[ok],colormap=:balance,colorrange=(-1,1),markersize=6)
    xlims!(ax,-1.05,1.05); ylims!(ax,-1.05,1.05)
end
Colorbar(fig[:,4];limits=(-1,1),colormap=:balance,label="Field value")
emit_figure(fig,"12_spn_dateline")
