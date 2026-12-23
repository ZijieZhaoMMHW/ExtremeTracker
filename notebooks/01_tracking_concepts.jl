# %% [markdown]
# # 01 · What happens when a surface patch splits or merges?
#
# Follow three small masks over eight days. Test periodic longitude, a split and a merger. Each color represents one track within a row. White means no event.
#
# Run the steps in order from the repository root. Each figure uses the arrays computed above it.
#
# ## 1. Set up the session
#
# Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.
# %%
include(isfile("bootstrap.jl") ? "bootstrap.jl" : "notebooks/bootstrap.jl")
# %% [markdown]
# ## 2. Read the three daily masks
#
# Select the three named cases from the test file. Each mask uses longitude × latitude × day. Set the minimum initial patch size to one cell.
# %%
fixture=matread(joinpath(ROOT,"test","fixtures","overlap.mat"))
selected=[findfirst(==(name),vec(fixture["names"])) for name in ["periodic","split","merge"]]
concept_masks=fixture["inputs"][selected]
println(size.(concept_masks))
# %% [markdown]
# ## 3. Link daily patches by overlap
#
# Join the first and last longitude columns. Two patches link if the overlap covers at least half of the smaller patch. Check every history against the stored results. The cases give one, one and two tracks respectively.
# %%
fixture = matread(joinpath(ROOT,"test","fixtures","overlap.mat"))
concept_tracks=[track_mhw_3d(mask,vec(fixture["lon"]),vec(fixture["lat"]),1) for mask in concept_masks]
@testset "MATLAB periodic / split / merge" begin
    for (k,i) in enumerate(selected)
        expected=overlap_from_mat(fixture["outputs"][i])
        @test strict_overlap_equal(concept_tracks[k],expected)
        @test partition_equal(concept_tracks[k],expected,size(concept_masks[k]))
        println(fixture["names"][i],": ",length(concept_tracks[k])," tracks; splits=",
            [(t.split_day,t.split_num) for t in concept_tracks[k]])
    end
end
# %% [markdown]
# ## 4. Plot the daily identities
#
# Assign each pair of longitude and latitude indices to the track that owns it. Inspect days 4, 5 and 8. Both branches of the split keep one identity. The merged patch is divided between the two incoming tracks.
# %%
fig = Figure(size=(1090,750))
for (row,name) in enumerate(["Seam","Split","Merge"])
    lab = labels(concept_tracks[row],size(concept_masks[row]))
    for (col,d) in enumerate([4,5,8])
        ax = Axis(fig[row,col],title=panel(3(row-1)+col,"$name, day $d"),
            xlabel="Longitude index",ylabel="Latitude index",xticks=[1,4,8,12],yticks=[1,3,5,7])
        heatmap!(ax,lab[:,:,d];colormap=Makie.Categorical([:white,:royalblue,:darkorange]),colorrange=(-0.5,2.5))
        outside!(ax,row,col,3)
    end
end
emit_figure(fig,"01_overlap_evolution")
# %% [markdown]
# ## 5. Replace the split with a one-cell shift
#
# Hold one cell for five days, then move it one column east for five days. Both segments survive the five-day rule. Compare days 5 and 6. The two segments have no overlap but form a continuous path through time.
# %%
mask = falses(4,3,10)
mask[2,2,1:5] .= true
mask[3,2,6:10] .= true
overlap = track_mhw_3d(mask,1:4,1:3,1)
direct,_ = track_mhw_3d_connected(mask;connectivity=26)
@test length(overlap)==2 && length(direct)==1
fig = Figure(size=(760,610))
for (row,(name,result)) in enumerate([("Overlap",overlap),("Direct",direct)])
    lab = labels(result,size(mask))
    for (col,d) in enumerate([5,6])
        ax = Axis(fig[row,col],title=panel(2(row-1)+col,"$name, day $d"),
            xticks=1:4,yticks=1:3,xlabel="Longitude index",ylabel="Latitude index")
        heatmap!(ax,lab[:,:,d];colormap=Makie.Categorical([:white,:royalblue,:darkorange]),colorrange=(-0.5,2.5))
        outside!(ax,row,col,2)
    end
end
emit_figure(fig,"01_method_difference")
# %% [markdown]
# ## 6. Prepare a numeric field safely
#
# For the supplied real field in example 02, only finite positive values count. Apply this test explicitly before either tracking method.
# %%
raw=reshape([NaN,-0.2,0.0,0.7,Inf,2.0],3,2)
positive=isfinite.(raw).&(raw.>0)
@test count(positive)==2
println("finite && value > 0 mask = ",positive)
# %% [markdown]
# ## What to look for
#
# The split begins on day 5 and remains in the history through day 8. A change in shape alone cannot tell you whether an identity was preserved. Inspect the assigned cells and their day labels.
