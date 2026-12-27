# Paired functions

Run Julia from the activated package with `using MHWTracking`. In MATLAB run `setup_extremetracker` at the repository root. The shared Julia module loads its implementation files directly from this directory.

| Guide | Julia | MATLAB | Purpose |
|---|---|---|---|
| [track_mhw_3d](track_mhw_3d) | [source](track_mhw_3d/julia/track_mhw_3d.jl) | [mhwtrack](track_mhw_3d/matlab/mhwtrack.m) | Daily patch overlap following [Sun et al. (2023)](https://doi.org/10.1016/j.pocean.2022.102947). |
| [track_mhw_3d_connected](track_mhw_3d_connected) | [source](track_mhw_3d_connected/julia/track_mhw_3d_connected.jl) | [track_mhw_3d_connected](track_mhw_3d_connected/matlab/track_mhw_3d_connected.m) | Space–time connectivity as in the [Ocetrac](https://github.com/ocetrac/ocetrac) workflow described by [Scannell et al. (2024)](https://doi.org/10.1175/JTECH-D-23-0126.1). |
| [track_mhw_4d_overlap](track_mhw_4d_overlap) | [source](track_mhw_4d_overlap/julia/track_mhw_4d_overlap.jl) | [track_mhw_4d_overlap](track_mhw_4d_overlap/matlab/track_mhw_4d_overlap.m) | Link daily 3-D objects by voxel overlap following [Sun et al. (2023)](https://doi.org/10.1038/s41561-023-01325-w), without smoothing. |
| [track_mhw_4d_overlap_llc](track_mhw_4d_overlap_llc) | [source](track_mhw_4d_overlap_llc/julia/track_mhw_4d_overlap_llc.jl) | [track_mhw_4d_overlap_llc](track_mhw_4d_overlap_llc/matlab/track_mhw_4d_overlap_llc.m) | Link daily volumes across native LLC tiles using voxel overlap and resolve mergers across rotated seams. |
| [track_mhw_4d_lonlat](track_mhw_4d_lonlat) | [source](track_mhw_4d_lonlat/julia/track_mhw_4d_lonlat.jl) | [track_mhw_4d_lonlat](track_mhw_4d_lonlat/matlab/track_mhw_4d_lonlat.m) | Track connected volumes on a regular longitude × latitude × depth × time grid. |
| [track_mhw_4d_llc](track_mhw_4d_llc) | [source](track_mhw_4d_llc/julia/track_mhw_4d_llc.jl) | [track_mhw_4d_llc](track_mhw_4d_llc/matlab/track_mhw_4d_llc.m) | Track connected volumes across LLC tiles. |
| [grid_nearby_index](grid_nearby_index) | [source](grid_nearby_index/julia/grid_nearby_index.jl) | [grid_nearby_index](grid_nearby_index/matlab/grid_nearby_index.m) | Build a rectangular coordinate window around each grid center. |
| [convzz](convzz) | [source](convzz/julia/convzz.jl) | [convzz](convzz/matlab/convzz.m) | Average a two-dimensional field over a reusable neighbor table. |
| [knn_smooth](knn_smooth) | [source](knn_smooth/julia/knn_smooth.jl) | [knn_smooth](knn_smooth/matlab/knn_smooth.m) | Average the k nearest ocean centers on a sphere. |
| [spn](spn) | [source](spn/julia/spn.jl) | [spn](spn/matlab/spn.m) | Compare surface events using a common polar disk and five lifetime stages. |
| [bwconncomp_periodic_lon](bwconncomp_periodic_lon) | [source](bwconncomp_periodic_lon/julia/bwconncomp_periodic_lon.jl) | [bwconncomp_periodic_lon](bwconncomp_periodic_lon/matlab/bwconncomp_periodic_lon.m) | Extract periodic image or space-time components. |
| [load_seam_edges](load_seam_edges) | [source](load_seam_edges/julia/load_seam_edges.jl) | [load_seam_edges](load_seam_edges/matlab/load_seam_edges.m) | Read validated undirected one-based LLC seam pairs. |
