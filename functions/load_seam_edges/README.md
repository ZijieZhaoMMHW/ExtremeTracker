# load_seam_edges

Read validated undirected one-based LLC seam pairs.

With no arguments use the [bundled LLC90 grid](../../data/llc_grid/README.md). Julia returns an LLCTopology containing seam_edges. MATLAB returns the edge matrix. To select a subset use `load_seam_edges(key="cornerEdges")` in Julia or `load_seam_edges([],'cornerEdges')` in MATLAB. Both accept an explicit MAT file and grid shape.

[Julia](julia/load_seam_edges.jl) · [MATLAB](matlab/load_seam_edges.m) · [MATLAB walkthrough](../../examples/matlab/11_contacts.md) · [Julia notebook](../../notebooks/11_corner_contacts.ipynb) · [Tests](../../test/test_seam_edges.jl)

## Real-data walkthrough

[Subsurface North Atlantic](../../notebooks/16_llc_tracks.ipynb) · Recover four native LLC events and trace a contact between tiles 3 and 11. [Julia](../../examples/example_volume.jl) · [MATLAB walkthrough](../../examples/matlab/16_llc.md) · [MATLAB code](../../examples/example_volume.m)
