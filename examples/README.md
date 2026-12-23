# Examples in MATLAB and Julia

[MATLAB walkthroughs](matlab/README.md) · [Julia notebooks and gallery](../notebooks/README.md) · [Five real-data cases](../docs/field_cases.md)

Choose a topic below. Read the MATLAB walkthrough on GitHub or open the executed Julia notebook. The code columns link to the files behind each example.

| Topic | MATLAB | MATLAB code | Julia | Julia code |
|---|---|---|---|---|
| 01 · Splits and mergers | [Walkthrough](matlab/01_overlap.md) | [example_overlap.m](example_overlap.m) | [Notebook](../notebooks/01_tracking_concepts.ipynb) | [Notebook source](../notebooks/01_tracking_concepts.jl) |
| 02 · 731 days of surface heatwaves | [Walkthrough](matlab/02_surface.md) | [example_3d.m](example_3d.m) | [Notebook](../notebooks/02_real_3d.ipynb) | [example_3d.jl](example_3d.jl) |
| 03 · 4-D longitude crossing | [Walkthrough](matlab/03_lonlat.md) | [example_4d_lonlat.m](example_4d_lonlat.m) | [Notebook](../notebooks/03_regular_4d.ipynb) | [example_4d_lonlat.jl](example_4d_lonlat.jl) |
| 04 · A single LLC90 seam | [Walkthrough](matlab/04_llc.md) | [example_4d_llc.m](example_4d_llc.m) | [Notebook](../notebooks/04_llc_seams.ipynb) | [example_4d_llc.jl](example_4d_llc.jl) |
| 05 · Event boundaries in SPN | [Walkthrough](matlab/05_normalization.md) | [example_normalization.m](example_normalization.m) | [Notebook](../notebooks/05_auxiliary_spn.ipynb) | [Notebook source](../notebooks/05_auxiliary_spn.jl) |
| 06 · Daily ownership and duration | [Walkthrough](matlab/06_audit.md) | [example_audit.m](example_audit.m) | [Notebook](../notebooks/06_validation_performance.ipynb) | [Notebook source](../notebooks/06_validation_performance.jl) |
| 07 · Tasman Sea SST anomalies | [Walkthrough](matlab/07_tasman.md) | [example_tasman_spn.m](example_tasman_spn.m) | [Notebook](../notebooks/07_tasman_sea_spn.ipynb) | [example_tasman_spn.jl](example_tasman_spn.jl) |
| 08 · Motion across 0° | [Walkthrough](matlab/08_motion.md) | [example_connected.m](example_connected.m) | [Notebook](../notebooks/08_direct_motion.ipynb) | [example_connected.jl](example_connected.jl) |
| 09 · Spherical KNN | [Walkthrough](matlab/09_smoothing.md) | [example_smoothing.m](example_smoothing.m) | [Notebook](../notebooks/09_knn_smoothing.ipynb) | [example_smoothing.jl](example_smoothing.jl) |
| 10 · Two archived 4-D events | [Walkthrough](matlab/10_replay.md) | [example_replay.m](example_replay.m) | [Notebook](../notebooks/10_archived_events.ipynb) | [example_replay.jl](example_replay.jl) |
| 11 · LLC90 corner contacts | [Walkthrough](matlab/11_contacts.md) | [example_contacts.m](example_contacts.m) | [Notebook](../notebooks/11_corner_contacts.ipynb) | [Notebook source](../notebooks/11_corner_contacts.jl) |
| 12 · SPN interpolation buffer | [Walkthrough](matlab/12_buffer.md) | [example_buffer.m](example_buffer.m) | [Notebook](../notebooks/12_spn_dateline.ipynb) | [Notebook source](../notebooks/12_spn_dateline.jl) |
| 13 · Western North Atlantic coast | [Walkthrough](matlab/13_atlantic.md) | [example_atlantic.m](example_atlantic.m) | [Notebook](../notebooks/13_atlantic_neighbors.ipynb) | [example_atlantic.jl](example_atlantic.jl) |
| 14 · Eastern tropical Pacific | [Walkthrough](matlab/14_pacific.md) | [example_pacific.m](example_pacific.m) | [Notebook](../notebooks/14_pacific_tracks.ipynb) | [example_pacific.jl](example_pacific.jl) |
| 15 · Southern Ocean date line | [Walkthrough](matlab/15_dateline.md) | [example_volume.m](example_volume.m) | [Notebook](../notebooks/15_dateline_tracks.ipynb) | [example_volume.jl](example_volume.jl) |
| 16 · Subsurface North Atlantic | [Walkthrough](matlab/16_llc.md) | [example_volume.m](example_volume.m) | [Notebook](../notebooks/16_llc_tracks.ipynb) | [example_volume.jl](example_volume.jl) |
| 17 · Australian heatwave | [Walkthrough](matlab/17_australia.md) | [example_australia.m](example_australia.m) | [Notebook](../notebooks/17_australia_era5.ipynb) | [example_australia.jl](example_australia.jl) |

## Run an example

In MATLAB, start at the repository root and run `setup_extremetracker` once, then `example_connected`. Each example opens its own figure. Pass `false` as the last argument to skip plotting. For examples 10, 15 and 16, specify the grid or case as shown below.

```matlab
setup_extremetracker
example_replay('lonlat')
example_replay('llc')
example_volume('dateline')
example_volume('llc')
```

For Julia, [set up the package](../README.md#run-julia) and run `julia --project=. examples/example_connected.jl`. Notebook source files use the [notebook environment](../notebooks/README.md#reproduce).

Example 07 requires the [Tasman Sea inputs](../data/tasman_sea/README.md). Run `python3 examples/fetch_tasman.py` or set `MHW_TASMAN_DATA_DIR` to an existing local copy. Call `example_tasman_spn(0)` for the event footprint or `example_tasman_spn(1)` for the surrounding field.

MATLAB and Julia use one-based indices. Day numbers are relative to the input unless an archive origin or explicit time mapping is provided.

## Export MATLAB figures

From the repository root on macOS or Linux, run this command to export the Pacific example at 200 dpi.

```sh
matlab -nodisplay -batch "setup_extremetracker; set(groot,'DefaultFigureVisible','off'); example_pacific(true); print(gcf,'pacific.png','-dpng','-r200')"
```

To export several topics together, use [render_matlab_examples](matlab/README.md#run-the-examples). The [panel settings](private/example_panel.m) use MATLAB's default font and apply only to the example axes.
