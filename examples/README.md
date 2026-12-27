# Examples in MATLAB and Julia

[MATLAB walkthroughs](matlab/README.md) · [Julia notebooks and gallery](../notebooks/README.md) · [Seven real-data walkthroughs](../docs/field_cases.md)

Choose a topic below. Read the MATLAB walkthrough on GitHub or open the executed Julia notebook. The same steps, explanations and figures appear in both. The code columns link to the MATLAB sections and Julia cells displayed in each guide.

| Topic | MATLAB | MATLAB code | Julia | Julia code |
|---|---|---|---|---|
| 01 · Splits and mergers | [Walkthrough](matlab/01_overlap.md) | [Script](matlab/code/walk_01_overlap.m) | [Notebook](../notebooks/01_tracking_concepts.ipynb) | [Source](../notebooks/01_tracking_concepts.jl) |
| 02 · 731 days of surface heatwaves | [Walkthrough](matlab/02_surface.md) | [Script](matlab/code/walk_02_surface.m) | [Notebook](../notebooks/02_real_3d.ipynb) | [Source](../notebooks/02_real_3d.jl) |
| 03 · 4-D longitude crossing | [Walkthrough](matlab/03_lonlat.md) | [Script](matlab/code/walk_03_lonlat.m) | [Notebook](../notebooks/03_regular_4d.ipynb) | [Source](../notebooks/03_regular_4d.jl) |
| 04 · A single LLC90 seam | [Walkthrough](matlab/04_llc.md) | [Script](matlab/code/walk_04_llc.m) | [Notebook](../notebooks/04_llc_seams.ipynb) | [Source](../notebooks/04_llc_seams.jl) |
| 05 · Tasman Sea SST anomalies | [Walkthrough](matlab/05_tasman.md) | [Script](matlab/code/walk_05_tasman.m) | [Notebook](../notebooks/05_tasman_sea_spn.ipynb) | [Source](../notebooks/05_tasman_sea_spn.jl) |
| 06 · Motion across 0° | [Walkthrough](matlab/06_motion.md) | [Script](matlab/code/walk_06_motion.m) | [Notebook](../notebooks/06_direct_motion.ipynb) | [Source](../notebooks/06_direct_motion.jl) |
| 07 · Spherical KNN | [Walkthrough](matlab/07_smoothing.md) | [Script](matlab/code/walk_07_smoothing.m) | [Notebook](../notebooks/07_knn_smoothing.ipynb) | [Source](../notebooks/07_knn_smoothing.jl) |
| 08 · Two archived 4-D events | [Walkthrough](matlab/08_replay.md) | [Script](matlab/code/walk_08_replay.m) | [Notebook](../notebooks/08_archived_events.ipynb) | [Source](../notebooks/08_archived_events.jl) |
| 09 · LLC90 corner contacts | [Walkthrough](matlab/09_contacts.md) | [Script](matlab/code/walk_09_contacts.m) | [Notebook](../notebooks/09_corner_contacts.ipynb) | [Source](../notebooks/09_corner_contacts.jl) |
| 10 · SPN interpolation buffer | [Walkthrough](matlab/10_buffer.md) | [Script](matlab/code/walk_10_buffer.m) | [Notebook](../notebooks/10_spn_dateline.ipynb) | [Source](../notebooks/10_spn_dateline.jl) |
| 11 · Western North Atlantic coast | [Walkthrough](matlab/11_atlantic.md) | [Script](matlab/code/walk_11_atlantic.m) | [Notebook](../notebooks/11_atlantic_neighbors.ipynb) | [Source](../notebooks/11_atlantic_neighbors.jl) |
| 12 · Eastern tropical Pacific | [Walkthrough](matlab/12_pacific.md) | [Script](matlab/code/walk_12_pacific.m) | [Notebook](../notebooks/12_pacific_tracks.ipynb) | [Source](../notebooks/12_pacific_tracks.jl) |
| 13 · Southern Ocean date line | [Walkthrough](matlab/13_dateline.md) | [Script](matlab/code/walk_13_dateline.m) | [Notebook](../notebooks/13_dateline_tracks.ipynb) | [Source](../notebooks/13_dateline_tracks.jl) |
| 14 · Subsurface North Atlantic | [Walkthrough](matlab/14_llc.md) | [Script](matlab/code/walk_14_llc.m) | [Notebook](../notebooks/14_llc_tracks.ipynb) | [Source](../notebooks/14_llc_tracks.jl) |
| 15 · Australian heatwave | [Walkthrough](matlab/15_australia.md) | [Script](matlab/code/walk_15_australia.m) | [Notebook](../notebooks/15_australia_era5.ipynb) | [Source](../notebooks/15_australia_era5.jl) |
| 16 · Southern Ocean overlap | [Walkthrough](matlab/16_dateline_overlap.md) | [Script](matlab/code/walk_16_dateline_overlap.m) | [Notebook](../notebooks/16_dateline_overlap.ipynb) | [Source](../notebooks/16_dateline_overlap.jl) |
| 17 · North Atlantic LLC overlap | [Walkthrough](matlab/17_llc_overlap.md) | [Script](matlab/code/walk_17_llc_overlap.m) | [Notebook](../notebooks/17_llc_overlap.ipynb) | [Source](../notebooks/17_llc_overlap.jl) |

For a tracking-only comparison using the same Southern Ocean input as Example 13, see [daily 3-D overlap](../functions/track_mhw_4d_overlap/README.md) and the supplementary [MATLAB](example_4d_overlap.m) and [Julia](example_4d_overlap.jl) scripts.

For the North Atlantic mask in Example 14, compare [daily overlap on native LLC tiles](../functions/track_mhw_4d_overlap_llc/README.md) with and without the seam table. The [MATLAB](example_4d_overlap_llc.m) and [Julia](example_4d_overlap_llc.jl) scripts identify the track that crosses tiles 3 and 11 and show the effect of the daily size threshold.

## Run a walkthrough

Start from the repository root. In MATLAB, run `setup_extremetracker` and then `walk_12_pacific`, or follow the [Pacific guide](matlab/12_pacific.md) one section at a time. For Julia, follow the [notebook setup](../notebooks/README.md#reproduce) and run [the same steps](../notebooks/12_pacific_tracks.ipynb) in order.

## Short examples

In MATLAB, start at the repository root and run `setup_extremetracker` once, then `example_connected`. Each example opens its own figure. Pass `false` as the last argument to skip plotting. For examples 08, 13 and 14, specify the grid or case as shown below.

```matlab
setup_extremetracker
example_replay('lonlat')
example_replay('llc')
example_volume('dateline')
example_volume('llc')
```

For Julia, [set up the package](../README.md#run-julia) and run `julia --project=. examples/example_connected.jl`. Notebook source files use the [notebook environment](../notebooks/README.md#reproduce).

Example 05 requires the [Tasman Sea inputs](../data/tasman_sea/README.md). Run `python3 examples/fetch_tasman.py` or set `MHW_TASMAN_DATA_DIR` to an existing local copy. Call `example_tasman_spn(0)` for the event footprint or `example_tasman_spn(1)` for the surrounding field.

MATLAB and Julia use one-based indices. Day numbers are relative to the input unless an archive origin or explicit time mapping is provided.

## Export MATLAB figures

From the repository root on macOS or Linux, export both Pacific figures to `examples/output/matlab`.

```sh
matlab -nodisplay -batch "setup_extremetracker; render_matlab_examples([],12)"
```

To export several topics together, use [render_matlab_examples](matlab/README.md#run-the-examples). The [panel settings](private/example_panel.m) use MATLAB's default font and apply only to the example axes.
