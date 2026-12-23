# %% [markdown]
# # 13 · Which ocean cells enter a coastal average?
#
# Compare a 3° window and the 49 nearest wet centers in the western North Atlantic on 1 July 2015. Both methods start with the same binary heatwave mask.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
include(joinpath(ROOT,"notebooks","case_plots.jl"))
# %% [markdown]
# ## 2. Read the coastal snapshot
#
# Convert the presence mask to floating point. Exclude land by setting its values to NaN. Keep zero for ocean cells without a heatwave.
# %%
f = matread(joinpath(ROOT, "data", "cases", "atlantic.mat"))
lon, lat = vec(f["lon"]), vec(f["lat"])
wet, raw = Bool.(f["wet"]), Float64.(f["raw"])
raw[.!wet] .= NaN  # Exclude missing neighbors from the denominator.
println(size(raw))
# %% [markdown]
# ## 3. Calculate the two fractions
#
# Use a 1.5° half-width and compare with the 49 nearest wet centers. The three-cell margin supplies neighbors to the coordinate window. Count changes only in the interior at an inclusive threshold of 0.5.
# %%
window = grid_nearby_index(lon, lat, 1.5)
box = convzz(raw, window, wet)
near, neighbors = knn_smooth(raw, lon, lat, wet, 49)
@assert isequal(near, convzz(raw, neighbors, wet))
ix, iy = 4:length(lon)-3, 4:length(lat)-3
@assert isequal(box[ix,iy], f["window_reference"][ix,iy])
changed = (box .>= 0.5) .!= (near .>= 0.5)
println("Wet interior cells $(count(wet[ix,iy])), changed decisions $(count(changed[ix,iy]))")
a = (;raw,lon,lat,wet,box,near,window,neighbors,changed)
x,y = ix,iy
println(count(wet[x,y])," wet centers and ",count(changed[x,y])," changes")
# %% [markdown]
# ## 4. Map the interior
#
# The black line follows the edge of the wet mask. Gray marks land. At a common scale, compare the two gradients along the coast.
# %%
fig=Figure(size=(1180,387))
for (j,(title,field)) in enumerate(zip(["(a) MHW mask","(b) 3° window","(c) 49 nearest neighbors"],[a.raw,box,a.near]))
    ax=Axis(fig[1,j];title,xlabel="Longitude (°E)",ylabel=j==1 ? "Latitude (°N)" : "")
    geographic!(ax,-70:5:-55,30:5:45;col=j)
    heatmap!(ax,a.lon[x].-360,a.lat[y],field[x,y];colorrange=(0,1),colormap=:viridis,nan_color=:gray75)
    contour!(ax,a.lon[x].-360,a.lat[y],Float64.(a.wet[x,y]);levels=[0.5],linewidth=1.6,color=:black)
end
Colorbar(fig[1,4];colormap=:viridis,limits=(0,1),label="Active fraction")
emit_figure(fig,"13_atlantic_fractions")
# %% [markdown]
# ## 5. Inspect the largest change across the threshold
#
# Of 1,831 wet centers, 18 change classification. Find the largest difference among them. The cross marks the target, orange marks active neighbors and blue marks inactive neighbors.
# %%
selected=findall(a.changed[x,y])
@test !isempty(selected)
candidates=[CartesianIndex(x[i[1]],y[i[2]]) for i in selected]
p=candidates[argmax([abs(a.near[i]-a.box[i]) for i in candidates])]
println("Threshold changes ",length(selected)," / ",count(a.wet[x,y])," wet centers")
fig=Figure(size=(960,450))
for (j,(title,ids)) in enumerate([("Window",a.window[p]),("Spherical KNN",a.neighbors[p])])
    q=filter(i->a.wet[i],ids)
    pts=CartesianIndices(a.wet)[q]
    ax=Axis(fig[1,j],title=panel(j,"$title ($(Int(sum(a.raw[q])))/$(length(q)) active)"),
        xlabel="Longitude (°E)",ylabel="Latitude (°N)",backgroundcolor=sea)
    geographic!(ax,-78:2:-70,38:2:44;col=j)
    gridlines!(ax)
    scatter!(ax,a.lon[getindex.(pts,1)].-360,a.lat[getindex.(pts,2)];
        color=[a.raw[i]>0 ? "#d05d2f" : "#1e7792" for i in q],markersize=17)
    scatter!(ax,[a.lon[p[1]]-360],[a.lat[p[2]]];marker=:xcross,markersize=25,color=:black)
    xlims!(ax,a.lon[p[1]]-364.2,a.lon[p[1]]-355.8)
    ylims!(ax,a.lat[p[2]]-3.5,a.lat[p[2]]+3.5)
end
emit_figure(fig,"13_neighbor_decision")
# %% [markdown]
# ## 6. Verify the neighbor lists
#
# Check the stored ordering, both means and all changed classifications. Reuse a neighbor list for another day only when the grid and the wet mask stay fixed.
# %%
ref=refcase("atlantic")
@test all(a.neighbors[i]==vecmat(ref["neighbors"][i]) for i in eachindex(a.neighbors))
@test isequal(box,ref["box"]) && isequal(a.near,ref["near"])
@test isequal(a.changed,ref["changed"])
# %% [markdown]
# ## What to look for
#
# At the selected center, the window contains 0 active cells out of 18. The spherical search extends farther across the available ocean and finds 25 out of 49. These neighbor lists are specific to the supplied crop.
