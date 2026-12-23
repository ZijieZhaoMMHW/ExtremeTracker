"""Read actual MAT v5/v7.3 seamEdges; return a reusable validated topology."""
load_seam_edges(path=joinpath(@__DIR__, "..", "..", "..", "data", "llc_grid", "seams.mat");
                grid_size=(90,90,13), key="seamEdges") =
    LLCTopology(matread(path)[String(key)],grid_size)
