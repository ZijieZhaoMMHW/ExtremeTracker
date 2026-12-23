using Pkg
Pkg.activate(@__DIR__;io=devnull)
using MHWTracking, CairoMakie, MAT, Statistics, Test, Printf
const ROOT = normpath(joinpath(@__DIR__, ".."))
const FIGURES = joinpath(@__DIR__, "figures")
mkpath(FIGURES)
CairoMakie.activate!(type="png")
include(joinpath(@__DIR__, "plot_style.jl"))
set_theme!(tracker_theme())
include(joinpath(ROOT, "test", "reference_helpers.jl"))
include(joinpath(@__DIR__, "helpers.jl"))
println("Julia ", VERSION, " | MHWTracking ", pkgversion(MHWTracking))

