# %% [markdown]
# # 03 · Can an event cross the longitude seam while changing depth?
#
# Construct a longitude × latitude × depth × day mask with three occupied cells. Longitude wraps. Latitude, depth and time are bounded.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## 2. Place two adjacent cells and a depth control
#
# A and B differ by one step in all four coordinates, including the periodic longitude step from column 1 to 8. C is two layers deeper than B on the same day.
# %%
mask=falses(8,6,4,4)
mask[1,3,1,1]=true # A
mask[8,4,2,2]=true # B
mask[8,4,4,2]=true # C
println(findall(mask))
# %% [markdown]
# ## 3. Track the three cells
#
# An 80-neighbor search allows each coordinate to change by at most one step. Set the minimum duration to one day so the isolated control survives. Both A and B should receive the same label.
# %%
tracks,info=track_mhw_4d_lonlat(mask;min_duration=1)
@test length(tracks)==2
lab=labels(tracks,size(mask)); coords=findall(mask)
@test lab[1,3,1,1]==lab[8,4,2,2]!=lab[8,4,4,2]
# %% [markdown]
# ## 4. Plot the projection and two horizontal slices
#
# The first panel combines all dates and latitudes. The two maps isolate the slices that join across the seam. Color identifies the event.
# %%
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
for d in 1:2
    a = Axis(fig[1,d+1],title=panel(d+1,"Day $d, layer $d"),xticks=1:8,yticks=1:6,
        xlabel="Longitude index",ylabel="Latitude index")
    heatmap!(a,lab[:,:,d,d];colormap=Makie.Categorical([:white,:royalblue,:darkorange]),colorrange=(-0.5,2.5))
    outside!(a,1,d,1)
end
emit_figure(fig,"03_regular_4d_connections")
# %% [markdown]
# ## 5. Repeat the check on eight stored masks
#
# Compare daily indices and voxel counts against each stored track before plotting the number of events in that test.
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
# ## 6. Map local slices to archive days
#
# Adjacency follows local slice order. Repeated archive days are merged within each event. Supply the global mask size to interpret the output indices.
# %%
mapped,mapped_info=track_mhw_4d_lonlat(f["masks"][1];min_duration=1,
    time=vec(f["time"]),mask_size=Tuple(Int.(vec(f["global_size"]))),add_idx5_alias=true)
@test strict_indexed_equal(mapped,indexed_from_mat(f["mapped"],4))
println("Local-to-global time: ",vec(f["time"]))
println("First mapped event days: ",isempty(mapped) ? Int[] : mapped[1].day)
# %% [markdown]
# ## What to look for
#
# A and B form one event while C remains separate. Example 13 applies the same boundary rule to real Southern Ocean tracks and checks the result by rotating the grid.
