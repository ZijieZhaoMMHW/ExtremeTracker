# %% [markdown]
# # 06 · Can a moving cell form a six-day event?
#
# One cell moves east each day and alternates between two latitudes. The path crosses from 330°E to 0° on day 3. Successive footprints have no common cell.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## 2. Create a six-day mask
#
# Use 12 longitude columns and seven latitude rows. The occupied longitude indices are 11, 12, 1, 2, 3 and 4.
# %%
# A moving cell crosses the longitude seam with no same-cell overlap.
mask=falses(12,7,6)
for day=1:6
    mask[mod1(day+10,12),3+isodd(day),day]=true
end
println(findall(mask))
# %% [markdown]
# ## 3. Compare three definitions
#
# Allow one-day components for the six-neighbor search. The 26-neighbor method keeps one six-day event. Six neighbors give six singletons. Daily overlap gives zero retained tracks after its five-day filter.
# %%
t26,_=track_mhw_3d_connected(mask)
t6,_=track_mhw_3d_connected(mask;connectivity=6,min_duration=1)
overlap=track_mhw_3d(mask,0:30:330,-3:3,1)
@assert length(t26)==1 && length(t6)==6 && isempty(overlap)
println("26-neighbor event days ",only(t26).day," and indices ",only(t26).idx3)
# %% [markdown]
# ## 4. Plot the path across 0°
#
# Unwrap the longitude labels so the trajectory runs continuously across the dashed seam. Numbers give the local day. Color identifies a component within each panel.
# %%
fig=Figure(size=(1000,340))
for (j,(title,tracks)) in enumerate((("26 neighbors",t26),("6 neighbors",t6)))
    lab=labels(tracks,size(mask))
    points=findall(mask)
    ax=Axis(fig[1,j],title=panel(j,title))
    geographic!(ax,300:30:450,[-1,0];col=j)
    xlims!(ax,285,465)
    x=[300+30*(p[3]-1) for p in points]
    y=[p[2]-4 for p in points]
    lines!(ax,x,y;color=:gray70)
    vlines!(ax,[345];linestyle=:dash,color=:gray50)
    scatter!(ax,x,y;color=[EVENT_COLORS[lab[p]+1] for p in points],markersize=36)
    text!(ax,x,y;text=string.(1:6),align=(:center,:center),color=:white,fontsize=21,font=:bold)
    ylims!(ax,-1.4,0.4)
end
emit_figure(fig,"06_direct_motion")
# %% [markdown]
# ## 5. Check the indexed tracks
#
# Repeat both connectivity settings for eight reference masks. Compare daily memberships, including an empty mask, a periodic diagonal and a bounded latitude edge.
# %%
f=matread(joinpath(ROOT,"test","fixtures","direct.mat"))
@testset "MATLAB direct tracking" begin
    for (j,c) in enumerate((6,26)), i in eachindex(f["masks"])
        actual,_=track_mhw_3d_connected(f["masks"][i];connectivity=c,min_duration=1)
        @test strict_indexed_equal(actual,indexed_from_mat(f["outputs"][i,j],3))
    end
end
# %% [markdown]
# ## What to look for
#
# The six occupied cells are identical in both panels. A single diagonal step changes which dates can share an event ID.
