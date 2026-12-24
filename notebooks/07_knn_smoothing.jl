# %% [markdown]
# # 07 · Which neighbors count at high latitudes?
#
# As longitude lines converge, a fixed angular window and a fixed number of wet centers can cover different regions. Compare both at 0°, 75°N.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## 2. Create the grid and mask land
#
# The grid spacing is 30° in longitude and 15° in latitude. Exclude missing cells before averaging.
# %%
lon=0:30:330; lat=-75:15:75
ocean=trues(12,11); ocean[3:5,4:7].=false
data=zeros(12,11); data[[1,2,12],9:11].=1; data[.!ocean].=NaN;
# %% [markdown]
# ## 3. Calculate the two local means
#
# Use a half-width of 30° in both directions, then select the nine nearest wet centers on the sphere. Reuse the neighbor lists to check the second mean.
# %%
window=convzz(data,grid_nearby_index(lon,lat,30),ocean)
spherical,neighbors=knn_smooth(data,lon,lat,ocean,9)
@assert isequal(spherical,convzz(data,neighbors,ocean))
println("High-latitude fractions at 0°E, 75°N ",(window[1,end],spherical[1,end]))
# %% [markdown]
# ## 4. Map the fractions and mark the nine centers
#
# Gray cells are excluded. White circles show the nine selected centers. The western neighbor of the first column lies at 330°E on the right edge.
# %%
fig=Figure(size=(1180,315))
for (j,(name,field)) in enumerate((("Presence",data),("Coordinate window",window),("Nine ocean centers",spherical)))
    ax=Axis(fig[1,j],title=panel(j,name))
    geographic!(ax,0:90:270,-60:30:60;col=j)
    heatmap!(ax,collect(lon),collect(lat),field;colormap=:viridis,colorrange=(0,1),nan_color=:gray75)
    if j==3
        near=CartesianIndices(ocean)[neighbors[1,end]]
        scatter!(ax,[lon[p[1]] for p in near],[lat[p[2]] for p in near];color=:transparent,strokecolor=:white,strokewidth=2,markersize=13)
    end
end
Colorbar(fig[1,4];limits=(0,1),colormap=:viridis,label="Active fraction")
emit_figure(fig,"07_neighbor_selection")
# %% [markdown]
# ## 5. Check ties at the poles
#
# A second grid contains both poles. The target comes first. Equal distances are ordered by linear index. Validate each list and its mean against the stored values.
# %%
f=matread(joinpath(ROOT,"test","fixtures","direct.mat"))
s,nn=knn_smooth(f["data"],vec(f["lon"]),vec(f["lat"]),f["ocean"],4)
@test isequal(s,f["smoothed"])
@test all(nn[i]==vecmat(f["neighbors"][i]) for i in eachindex(nn))
println("Every neighbor list and smoothed value agrees.")
# %% [markdown]
# ## What to look for
#
# The window gives 1.00 at the selected northern center. Six of the nine nearest wet centers are active, giving 0.67. Example 11 traces the effect of a similar choice near a coast.
