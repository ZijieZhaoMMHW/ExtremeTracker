# %% [markdown]
# # 03 · Regular four-dimensional longitude, depth, and time connections
# The logical input is `[lon,lat,depth,time]`. Ordinary 80-connectivity is followed by periodic longitude connections; latitude, depth, and time are not periodic.
# This notebook presents manually interpretable four-dimensional cases and reruns comparisons with synthetic fixtures executed in MATLAB. Notebook 10 also replays an archived cross-boundary event.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## Longitude seams and depth/time diagonals
# A and B differ by one step across the longitude seam, latitude, depth, and time, so they connect. C is two depth levels away from B and distant from A, so it remains separate.
# The first panel projects all three cells onto the longitude and depth indices. The other panels show the two horizontal slices that join across the seam. Color identifies the event.
# %%
mask=falses(8,6,4,4)
mask[1,3,1,1]=true # A
mask[8,4,2,2]=true # B
mask[8,4,4,2]=true # C
tracks,info=track_mhw_4d_lonlat(mask;min_duration=1)
@test length(tracks)==2
lab=labels(tracks,size(mask)); coords=findall(mask)
println(info)
fig=Figure(size=(1130,395))
ax=Axis(fig[1,1],title="(a) All days",xlabel="Longitude index",ylabel="Depth index",
    yreversed=true,xticks=1:8,yticks=1:4,limits=(0.5,8.5,0.5,4.5))
gridlines!(ax)
for event_id in 1:length(tracks)
    pts=filter(p->lab[p]==event_id,coords)
    scatter!(ax,[p[1] for p in pts],[p[3] for p in pts];
        color=EVENT_COLORS[event_id+1],markersize=18,label="Event $event_id")
end
Legend(fig[2,1:3],ax;orientation=:horizontal)
label_panel(fig[1,2],lab[:,:,1,1];title="(b) Day 1, layer 1",maxlabel=2)
ax3=label_panel(fig[1,3],lab[:,:,2,2];title="(c) Day 2, layer 2",maxlabel=2)
outside!(ax3,1,2,1)
emit_figure(fig,"03_regular_4d_connections")
# %% [markdown]
# ## Synthetic MATLAB references: full event-field validation
# Compare day, idx4, nvoxels, and full event partitions rather than counts alone. Inputs and reference outputs come from the original MATLAB function.
# %%
f=matread(joinpath(ROOT,"test","fixtures","lonlat4d.mat"))
counts=Int[]
@testset "Regular 4D MATLAB fixtures" begin
    for i in eachindex(f["masks"])
        actual,details=track_mhw_4d_lonlat(f["masks"][i];min_duration=1)
        expected=indexed_from_mat(f["tracks"][i],4)
        @test strict_indexed_equal(actual,expected)
        @test partition_equal(actual,expected)
        push!(counts,length(actual))
    end
end
fig=Figure(size=(700,350))
ax=Axis(fig[1,1],title="Event count by test case",xlabel="Fixture index",ylabel="Events",xticks=eachindex(counts))
barplot!(ax,1:length(counts),counts;color=:royalblue,strokecolor=:black,strokewidth=1.3)
emit_figure(fig,"03_regular_4d_fixture_counts")
# %% [markdown]
# ## Mapping local time to global day labels
# Connectivity still follows local time positions. Global days need not be consecutive, and repeated output days are merged. `time` does not automatically stitch events across files.
# %%
mapped,mapped_info=track_mhw_4d_lonlat(f["masks"][1];min_duration=1,
    time=vec(f["time"]),mask_size=Tuple(Int.(vec(f["global_size"]))),add_idx5_alias=true)
@test strict_indexed_equal(mapped,indexed_from_mat(f["mapped"],4))
println("Local-to-global time: ",vec(f["time"]))
println("First mapped event days: ",isempty(mapped) ? Int[] : mapped[1].day)
