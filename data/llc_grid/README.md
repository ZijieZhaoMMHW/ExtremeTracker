# LLC90 topology

The supplied [seams.mat](seams.mat) is used without regridding. Its horizontal key is one-based, with `h = i + 90*(j-1) + 8100*(tile-1)`. There are 13 tiles of 90 × 90 cells. A seam row is an undirected horizontal contact, valid for depth and time differences from −1 through +1.

| MAT variable | Rows | Interpretation |
|---|---:|---|
| seamEdges | 6,910 | Full table used by both trackers |
| sharedEdges | 2,314 | Shared cell edges |
| cornerEdges | 4,596 | A shared vertex without a shared edge |
| oldEdges | 2,312 | Historical regression topology |
| addedPairs | 4,598 | Two additional shared edges and all vertex-only pairs |

The [spherical vertex list](spherical_vertex_pairs.csv) comes from the separate geometry check in the same validation dataset. Both validation drivers compare its undirected pairs with the default table. Tile numbers alone imply no links. The old grid fixture retains XC, YC and Z for visualization and historical regression tests.

```julia
using MHWTracking
full = load_seam_edges()
edge_only = load_seam_edges(key="sharedEdges")
```

```matlab
setup_extremetracker
grid = load(fullfile('data','llc_grid','seams.mat'));
full = grid.seamEdges;
edge_only = grid.sharedEdges;
```

[Inspect corner contacts](../../notebooks/11_corner_contacts.ipynb) · [Read the test protocol](../../docs/validation_report.md)
