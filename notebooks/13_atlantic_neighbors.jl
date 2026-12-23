# %% [markdown]
# # 13 · Which neighbors count near a coast?
# On 1 July 2015, the half-degree ECCOv4r4 surface mask contains active water next to dry cells in the western North Atlantic. Restore the wet mask, reproduce a saved 3° average, then test what happens when the neighbor count stays fixed. The same data run in MATLAB with `example_atlantic`.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
include(joinpath(ROOT,"notebooks","case_plots.jl"))
include(joinpath(ROOT,"examples","example_atlantic.jl"))
a=example_atlantic()
x,y=a.ix,a.iy
println("Input ",size(a.raw)," with a three-cell margin. Wet centers in the interior ",count(a.wet[x,y]))
# %% [markdown]
# ## Restore the original window
# At 0.5° spacing, ±1.5° covers up to 49 grid centers. A dry point is missing, while an inactive wet point contributes zero. Compare only the interior to the result computed on the full grid. Spherical KNN uses the 49 nearest wet points available in this excerpt, including the target.
# %%
box=convzz(a.raw,grid_nearby_index(a.lon,a.lat,1.5),a.wet)
source=matread(joinpath(ROOT,"data","cases","atlantic.mat"))
@test isequal(box[x,y],source["window_reference"][x,y])
@test all(isnan,box[.!a.wet])
fig=Figure(size=(1130,420))
for (j,(title,field)) in enumerate(zip(["A   Input mask","B   Window fraction","C   KNN fraction"],[a.raw,box,a.near]))
    ax=Axis(fig[1,j];title,xlabel="Longitude (°E)",ylabel=j==1 ? "Latitude (°N)" : "")
    heatmap!(ax,a.lon[x].-360,a.lat[y],field[x,y];colorrange=(0,1),colormap=:viridis,nan_color="#d9dee2")
end
Colorbar(fig[1,4];colormap=:viridis,limits=(0,1),label="Active fraction")
heading(fig,"Western North Atlantic  /  1 July 2015","Gray indicates dry or unavailable centers. The input is binary. Both smoothers average over wet neighbors.")
emit_figure(fig,"13_atlantic_fractions")
# %% [markdown]
# ## Inspect one changed decision
# Use the same inclusive 0.5 threshold for both smoothers. Pick the first changed center with the largest difference in fraction. Each dot below is an actual wet neighbor. A cross marks the target. All selections use the supplied crop.
# %%
changed=findall(a.changed[x,y])
@test !isempty(changed)
candidates=[CartesianIndex(x[i[1]],y[i[2]]) for i in changed]
p=candidates[argmax([abs(a.near[i]-a.box[i]) for i in candidates])]
println("Threshold changes ",length(changed)," / ",count(a.wet[x,y])," wet centers")
fig=Figure(size=(960,450))
for (j,(title,ids)) in enumerate([("Window",a.window[p]),("Spherical KNN",a.neighbors[p])])
    q=filter(i->a.wet[i],ids)
    pts=CartesianIndices(a.wet)[q]
    ax=Axis(fig[1,j],title="$title   ·   $(Int(sum(a.raw[q]))) of $(length(q)) active",
        xlabel="Longitude (°E)",ylabel="Latitude (°N)",backgroundcolor=sea)
    scatter!(ax,a.lon[getindex.(pts,1)].-360,a.lat[getindex.(pts,2)];
        color=[a.raw[i]>0 ? "#d05d2f" : "#1e7792" for i in q],markersize=13)
    scatter!(ax,[a.lon[p[1]]-360],[a.lat[p[2]]];marker=:xcross,markersize=24,color=:black)
    xlims!(ax,a.lon[p[1]]-364.2,a.lon[p[1]]-355.8)
    ylims!(ax,a.lat[p[2]]-3.5,a.lat[p[2]]+3.5)
end
heading(fig,"One target, two sets of wet neighbors","Orange denotes active cells. Blue denotes inactive cells. The black cross is included in each calculation.")
emit_figure(fig,"13_neighbor_decision")
# %% [markdown]
# ## Audit against MATLAB
# Check the order of every selected neighbor and every finite or missing fraction. For a larger application, compute the neighbor table on the desired domain and reuse it on each day with `convzz`.
# %%
ref=refcase("atlantic")
@test all(a.neighbors[i]==vecmat(ref["neighbors"][i]) for i in eachindex(a.neighbors))
@test isequal(box,ref["box"]) && isequal(a.near,ref["near"])
@test isequal(a.changed,ref["changed"])
