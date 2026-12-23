#!/usr/bin/env julia
# Run from the package root: julia --project=notebooks validation/make_figure.jl
using MHWTracking, CairoMakie, MAT, Dates, Printf

const PACKAGE_ROOT = normpath(joinpath(@__DIR__, ".."))
include(joinpath(PACKAGE_ROOT, "examples", "tasman_data.jl"))
include(joinpath(PACKAGE_ROOT, "notebooks", "tasman_visuals.jl"))

data_dir = get(ENV, "MHW_TASMAN_DATA_DIR", joinpath(PACKAGE_ROOT, "data", "tasman_sea"))
tasman = load_tasman_data(data_dir)
measured = run_or_load_tasman_spn(tasman, 0;
    output_dir=joinpath(PACKAGE_ROOT, "validation", "results"),
    recompute=get(ENV, "MHW_TASMAN_RECOMPUTE", "0") == "1")
result = measured.output
geometry = polar_mesh(result[4], result[5])
dates = Date(1982, 1, 1) .+ Day.(tasman.track.day .- 1)

fig = Figure(size=(1020, 650), fontsize=18)
for (column, day) in enumerate((1, 115, 230))
    letter = ('a', 'b', 'c')[column]
    ax = Axis(fig[1, column]; title="($letter) $(dates[day])",
        xlabel="Longitude (°E)", ylabel="Latitude (°N)", aspect=DataAspect(),
        xticks=80:25:180, yticks=-55:15:-25)
    heatmap!(ax, tasman.lon, tasman.lat, tasman.anomaly[:, :, day];
        colormap=:balance, colorrange=(-5, 5), nan_color=:lightgray)
    contour!(ax, tasman.lon, tasman.lat, tasman_mask(tasman, day);
        levels=[0.5], color=:black, linewidth=1.5)
    xlims!(ax, extrema(tasman.lon)...)
    ylims!(ax, extrema(tasman.lat)...)
end
Colorbar(fig[1, 4]; colormap=:balance, limits=(-5, 5),
    ticks=(-5:5:5), label="SST anomaly (°C)")

for (column, time_index) in enumerate((1, 3, 5))
    letter = ('d', 'e', 'f')[column]
    ax, _ = polar_panel(fig[2, column], geometry, result[3][:, :, time_index, 1, 1];
        title="($letter) Normalized t = $((time_index - 1) / 4)")
    ax.xlabel = "x / maximum radius"
    ax.ylabel = "y / maximum radius"
    ax.xticks = -1:1:1
    ax.yticks = -1:1:1
end
Colorbar(fig[2, 4]; colormap=:thermal, limits=(0, 5),
    ticks=(0:2.5:5), label="SST anomaly (°C)")
rowgap!(fig.layout, 22)
colgap!(fig.layout, 15)

destination = joinpath(PACKAGE_ROOT, "docs")
mkpath(destination)
save(joinpath(destination, "tasman_normalization.png"), fig; px_per_unit=3)

println("Saved the README figure. Complete-event radius = ", only(result[1]),
    " km. Verified cache reused = ", measured.cached)
