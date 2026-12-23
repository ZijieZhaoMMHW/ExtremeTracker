# load_seam_edges

Read validated undirected one-based LLC seam pairs.

With no arguments use the [bundled LLC90 grid](../../data/llc_grid/README.md). Julia returns an LLCTopology containing seam_edges. MATLAB returns the edge matrix. To select a subset use `load_seam_edges(key="cornerEdges")` in Julia or `load_seam_edges([],'cornerEdges')` in MATLAB. Both accept an explicit MAT file and grid shape.

[Julia](julia/load_seam_edges.jl) · [MATLAB](matlab/load_seam_edges.m) · [Example](../../notebooks/11_corner_contacts.ipynb) · [Tests](../../test/test_seam_edges.jl)
