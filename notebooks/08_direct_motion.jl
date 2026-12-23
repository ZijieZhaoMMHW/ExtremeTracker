# %% [markdown]
# # 08 · When does a moving footprint count as one event?
# Follow a single occupied cell for six days as it crosses 360° east. The row alternates between two latitudes, so consecutive cells touch only through a space-time diagonal.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
include(joinpath(ROOT,"examples","example_connected.jl"))
# %% [markdown]
# ## Compare ownership on an unwrapped axis
# The 26-neighbor method keeps the entire trajectory. Six-neighbor adjacency produces six one-day components before duration filtering. The overlap tracker finds no persistent event at its five-day threshold.
# %%
fig=Figure(size=(1000,340))
for (j,(title,tracks)) in enumerate((("26 neighbors",t26),("6 neighbors",t6)))
    lab=labels(tracks,size(mask))
    points=findall(mask)
    ax=Axis(fig[1,j],title=title,xlabel="Longitude (°E)",ylabel="Latitude (°)",xticks=(300:30:450,["300","330","0","30","60","90"]),yticks=[-1,0])
    x=[300+30*(p[3]-1) for p in points]
    y=[p[2]-4 for p in points]
    lines!(ax,x,y;color=:gray70)
    vlines!(ax,[345];linestyle=:dash,color=:gray50)
    scatter!(ax,x,y;color=[EVENT_COLORS[lab[p]+1] for p in points],markersize=22)
    text!(ax,x,y;text=string.(1:6),align=(:center,:center),color=:white,fontsize=12)
    ylims!(ax,-1.4,0.4)
end
emit_figure(fig,"08_direct_motion")
# %% [markdown]
# ## Check the MATLAB implementation
# Each track must contain the same indexed voxels in the same day order. The first fixture is empty. Later cases include periodic diagonals and bounded latitude.
# %%
f=matread(joinpath(ROOT,"test","fixtures","direct.mat"))
@testset "MATLAB direct tracking" begin
    for (j,c) in enumerate((6,26)), i in eachindex(f["masks"])
        actual,_=track_mhw_3d_connected(f["masks"][i];connectivity=c,min_duration=1)
        @test strict_indexed_equal(actual,indexed_from_mat(f["outputs"][i,j],3))
    end
end
