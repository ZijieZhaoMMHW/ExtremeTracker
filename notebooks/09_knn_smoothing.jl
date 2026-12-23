# %% [markdown]
# # 09 · Selecting ocean neighbors at high latitudes
# Compare a ±30° rectangular coordinate window with the nine nearest ocean centers. Longitude spacing in kilometers shrinks toward the poles. A fixed number of neighbors and a fixed angular window therefore sample different areas.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
include(joinpath(ROOT,"examples","example_smoothing.jl"))
# %% [markdown]
# ## Check which cells influence a boundary center
# White outlines identify the selected ocean neighbors at 0°E, 75°N. Gray cells are excluded land. Both means omit missing samples after defining their neighborhoods.
# %%
fig=Figure(size=(1100,390))
for (j,(name,field)) in enumerate((("Presence",data),("Coordinate window",window),("Nine ocean centers",spherical)))
    ax=Axis(fig[1,j],title=name,xlabel="Longitude (°E)",ylabel="Latitude (°)")
    heatmap!(ax,collect(lon),collect(lat),field;colormap=:viridis,colorrange=(0,1),nan_color=:gray75)
    if j==3
        near=CartesianIndices(ocean)[neighbors[1,end]]
        scatter!(ax,[lon[p[1]] for p in near],[lat[p[2]] for p in near];color=:transparent,strokecolor=:white,strokewidth=2,markersize=13)
    end
end
Colorbar(fig[2,:];vertical=false,limits=(0,1),colormap=:viridis,label="Active fraction")
emit_figure(fig,"09_neighbor_selection")
# %% [markdown]
# ## Verify tie handling at the poles
# The target is included first. Tied distances use one-based grid indices. Missing observations do not change the list.
# %%
f=matread(joinpath(ROOT,"test","fixtures","direct.mat"))
s,nn=knn_smooth(f["data"],vec(f["lon"]),vec(f["lat"]),f["ocean"],4)
@test isequal(s,f["smoothed"])
@test all(nn[i]==vecmat(f["neighbors"][i]) for i in eachindex(nn))
println("Every neighbor list and smoothed value agrees.")
