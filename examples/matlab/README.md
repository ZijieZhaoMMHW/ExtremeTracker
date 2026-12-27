# MATLAB walkthroughs

[ExtremeTracker](../../README.md) · [Function reference](../../functions/README.md) · [Julia notebooks](../../notebooks/README.md)

## Why do 19 tracks and six events cover the same ocean?

In the [eastern tropical Pacific example](12_pacific.md), both methods retain the same **199,070 cell-days**. Daily overlap preserves 19 track identities through splits and mergers. Direct connectivity groups those tracks into six events by following connected paths through space and time.

[Open the MATLAB script](code/walk_12_pacific.m) · [Compare the Julia notebook](../../notebooks/12_pacific_tracks.ipynb)

## Walkthroughs 01–17

Each MATLAB section corresponds to one Julia code cell. Both versions use the same English explanations, inputs, figure sequence and checks. Start with a data file or a small constructed mask, call the functions directly and plot the results. The diagrams use the same colors and panel order. Fonts, tick marks, local timings and floating-point residuals can differ.

All 17 examples are readable on GitHub. The repository includes everything needed for 16 of them. Only **05** requires a [separate data download](05_tasman.md). Examples 02 and 05 also support optional checks against [large reference files](../../docs/validation_report.md).

| MATLAB walkthrough | What to try | MATLAB code | Julia |
|---|---|---|---|
| [01 · Splits and mergers](01_overlap.md) | Follow two identities through a merger | [walk_01_overlap.m](code/walk_01_overlap.m) | [Notebook](../../notebooks/01_tracking_concepts.ipynb) |
| [02 · 731 days of surface heatwaves](02_surface.md) | Build a finite-positive mask and reproduce 4,277 tracks | [walk_02_surface.m](code/walk_02_surface.m) | [Notebook](../../notebooks/02_real_3d.ipynb) |
| [03 · 4-D longitude crossing](03_lonlat.md) | Change longitude, latitude, depth and day in one step | [walk_03_lonlat.m](code/walk_03_lonlat.m) | [Notebook](../../notebooks/03_regular_4d.ipynb) |
| [04 · A single LLC90 seam](04_llc.md) | Decode a pair of native horizontal indices | [walk_04_llc.m](code/walk_04_llc.m) | [Notebook](../../notebooks/04_llc_seams.ipynb) |
| [05 · Tasman Sea SST anomalies](05_tasman.md) | Compare two ways to sample 230 days of anomalies | [walk_05_tasman.m](code/walk_05_tasman.m) | [Notebook](../../notebooks/05_tasman_sea_spn.ipynb) |
| [06 · Motion across 0°](06_motion.md) | Compare overlap, 6 neighbors and 26 neighbors | [walk_06_motion.m](code/walk_06_motion.m) | [Notebook](../../notebooks/06_direct_motion.ipynb) |
| [07 · Spherical KNN](07_smoothing.md) | Inspect the nearest wet centers at 75°N | [walk_07_smoothing.m](code/walk_07_smoothing.m) | [Notebook](../../notebooks/07_knn_smoothing.ipynb) |
| [08 · Two archived 4-D events](08_replay.md) | Recover original day and layer numbers | [walk_08_replay.m](code/walk_08_replay.m) | [Notebook](../../notebooks/08_archived_events.ipynb) |
| [09 · LLC90 corner contacts](09_contacts.md) | Separate edge contacts from vertex-only pairs | [walk_09_contacts.m](code/walk_09_contacts.m) | [Notebook](../../notebooks/09_corner_contacts.ipynb) |
| [10 · SPN interpolation buffer](10_buffer.md) | Change the source region while holding the radius fixed | [walk_10_buffer.m](code/walk_10_buffer.m) | [Notebook](../../notebooks/10_spn_dateline.ipynb) |
| [11 · Western North Atlantic coast](11_atlantic.md) | Find the neighbors that change a coastal decision | [walk_11_atlantic.m](code/walk_11_atlantic.m) | [Notebook](../../notebooks/11_atlantic_neighbors.ipynb) |
| [12 · Eastern tropical Pacific](12_pacific.md) | Compare 19 overlap tracks with six connected events | [walk_12_pacific.m](code/walk_12_pacific.m) | [Notebook](../../notebooks/12_pacific_tracks.ipynb) |
| [13 · Southern Ocean date line](13_dateline.md) | Rotate the grid and compare all 9,937 occupied cells | [walk_13_dateline.m](code/walk_13_dateline.m) | [Notebook](../../notebooks/13_dateline_tracks.ipynb) |
| [14 · Subsurface North Atlantic](14_llc.md) | Find a track that crosses tiles 3 and 11 | [walk_14_llc.m](code/walk_14_llc.m) | [Notebook](../../notebooks/14_llc_tracks.ipynb) |
| [15 · Australian heatwave](15_australia.md) | Locate the peak in a 13-day ERA5 record | [walk_15_australia.m](code/walk_15_australia.m) | [Notebook](../../notebooks/15_australia_era5.ipynb) |
| [16 · Southern Ocean overlap](16_dateline_overlap.md) | Separate two tracks inside one connected event | [walk_16_dateline_overlap.m](code/walk_16_dateline_overlap.m) | [Notebook](../../notebooks/16_dateline_overlap.ipynb) |
| [17 · North Atlantic LLC overlap](17_llc_overlap.md) | Follow a track across a seam and repeat with the tiles disconnected | [walk_17_llc_overlap.m](code/walk_17_llc_overlap.m) | [Notebook](../../notebooks/17_llc_overlap.ipynb) |

## Run the examples

The examples were tested with MATLAB R2020a. Tracking uses Image Processing Toolbox. The original window smoother uses `nanmean` from Statistics and Machine Learning Toolbox. Julia and Jupyter are optional.

Start at the repository root. Copy the blocks on a page in order, or open the linked script and run it section by section. Start each topic in a fresh workspace. To run the Pacific example in full, enter

```matlab
setup_extremetracker
walk_12_pacific
```

The [style helper](../walkthrough_style.m) sets up axes, [color palettes](palettes/LICENSE.txt) and PNG export. The plotting commands appear in each walkthrough. Figures are saved to `examples/output/matlab`. The shorter `example_*.m` functions remain available for [quick runs](../README.md#short-examples).

To export the six figures for the Pacific, Southern Ocean and North Atlantic examples on macOS or Linux, run the following command from the repository root.

```sh
matlab -nodisplay -batch "setup_extremetracker; render_matlab_examples([], [12 13 14])"
```

The [export function](../render_matlab_examples.m) runs the scripts in separate workspaces. Replace `[]` with a folder path to change the destination. Use `render_matlab_examples()` for the 29 figures with bundled inputs. After [preparing the Tasman Sea files](05_tasman.md), use `render_matlab_examples([],1:17)` for all 34.
