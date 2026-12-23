# MATLAB walkthroughs

[ExtremeTracker](../../README.md) · [Function reference](../../functions/README.md) · [Julia notebooks](../../notebooks/README.md)

## Why do 19 tracks and six events cover the same ocean?

[Follow the Pacific example](14_pacific.md) · [Open the MATLAB script](code/walk_14_pacific.m) · [Compare the Julia notebook](../../notebooks/14_pacific_tracks.ipynb)

![Pacific heatwave footprints in May and June 1997. The top row uses daily overlap and the lower row uses connected components.](figures/14_pacific_identities.png)

Look at **9 June** in the middle column. Daily overlap preserves several track identities after patches meet. Following connected paths through space and time puts those patches in one event. Both methods retain the same **199,070 cell-days**. [Trace the 19 tracks into six groups](14_pacific.md) or [check the daily cell counts](06_audit.md).

## Real events and observations

Each MATLAB section corresponds to one Julia code cell. Both versions use the same English explanations, inputs, figure sequence and checks. Start with a data file or a small constructed mask, call the functions directly and plot the results. The diagrams use the same colors and panel order. Fonts, tick marks, local timings and floating-point residuals can differ.

All 17 examples are readable on GitHub. The repository includes everything needed for 16 of them. Only **07** requires a [separate data download](07_tasman.md). Examples 02 and 07 also support optional checks against [large reference files](../../docs/validation_report.md).

| MATLAB walkthrough | What to try | MATLAB code | Julia |
|---|---|---|---|
| [14 · Eastern tropical Pacific](14_pacific.md) | Compare 19 overlap tracks with six connected events | [walk_14_pacific.m](code/walk_14_pacific.m) | [Notebook](../../notebooks/14_pacific_tracks.ipynb) |
| [15 · Southern Ocean date line](15_dateline.md) | Rotate the grid and compare all 9,937 occupied cells | [walk_15_dateline.m](code/walk_15_dateline.m) | [Notebook](../../notebooks/15_dateline_tracks.ipynb) |
| [16 · Subsurface North Atlantic](16_llc.md) | Find a track that crosses tiles 3 and 11 | [walk_16_llc.m](code/walk_16_llc.m) | [Notebook](../../notebooks/16_llc_tracks.ipynb) |
| [13 · Western North Atlantic coast](13_atlantic.md) | Find the neighbors that change a coastal decision | [walk_13_atlantic.m](code/walk_13_atlantic.m) | [Notebook](../../notebooks/13_atlantic_neighbors.ipynb) |
| [17 · Australian heatwave](17_australia.md) | Locate the peak in a 13-day ERA5 record | [walk_17_australia.m](code/walk_17_australia.m) | [Notebook](../../notebooks/17_australia_era5.ipynb) |
| [07 · Tasman Sea SST anomalies](07_tasman.md) | Compare two ways to sample 230 days of anomalies | [walk_07_tasman.m](code/walk_07_tasman.m) | [Notebook](../../notebooks/07_tasman_sea_spn.ipynb) |

## Tracking, boundaries and checks

| MATLAB walkthrough | What to try | MATLAB code | Julia |
|---|---|---|---|
| [01 · Splits and mergers](01_overlap.md) | Follow two identities through a merger | [walk_01_overlap.m](code/walk_01_overlap.m) | [Notebook](../../notebooks/01_tracking_concepts.ipynb) |
| [02 · 731 days of surface heatwaves](02_surface.md) | Build a finite-positive mask and reproduce 4,277 tracks | [walk_02_surface.m](code/walk_02_surface.m) | [Notebook](../../notebooks/02_real_3d.ipynb) |
| [08 · Motion across 0°](08_motion.md) | Compare overlap, 6 neighbors and 26 neighbors | [walk_08_motion.m](code/walk_08_motion.m) | [Notebook](../../notebooks/08_direct_motion.ipynb) |
| [06 · Daily ownership and duration](06_audit.md) | Account for all 61 discarded cell-days | [walk_06_audit.m](code/walk_06_audit.m) | [Notebook](../../notebooks/06_validation_performance.ipynb) |
| [03 · 4-D longitude crossing](03_lonlat.md) | Change longitude, latitude, depth and day in one step | [walk_03_lonlat.m](code/walk_03_lonlat.m) | [Notebook](../../notebooks/03_regular_4d.ipynb) |
| [04 · A single LLC90 seam](04_llc.md) | Decode a pair of native horizontal indices | [walk_04_llc.m](code/walk_04_llc.m) | [Notebook](../../notebooks/04_llc_seams.ipynb) |
| [11 · LLC90 corner contacts](11_contacts.md) | Separate edge contacts from vertex-only pairs | [walk_11_contacts.m](code/walk_11_contacts.m) | [Notebook](../../notebooks/11_corner_contacts.ipynb) |
| [10 · Two archived 4-D events](10_replay.md) | Recover original day and layer numbers | [walk_10_replay.m](code/walk_10_replay.m) | [Notebook](../../notebooks/10_archived_events.ipynb) |

## Smoothing and spatial normalization

| MATLAB walkthrough | What to try | MATLAB code | Julia |
|---|---|---|---|
| [09 · Spherical KNN](09_smoothing.md) | Inspect the nearest wet centers at 75°N | [walk_09_smoothing.m](code/walk_09_smoothing.m) | [Notebook](../../notebooks/09_knn_smoothing.ipynb) |
| [05 · Event boundaries in SPN](05_normalization.md) | Compare event-only and surrounding fields | [walk_05_normalization.m](code/walk_05_normalization.m) | [Notebook](../../notebooks/05_auxiliary_spn.ipynb) |
| [12 · SPN interpolation buffer](12_buffer.md) | Change the source region while holding the radius fixed | [walk_12_buffer.m](code/walk_12_buffer.m) | [Notebook](../../notebooks/12_spn_dateline.ipynb) |

## Run the examples

The examples were tested with MATLAB R2020a. Tracking uses Image Processing Toolbox. The original window smoother uses `nanmean` from Statistics and Machine Learning Toolbox. Julia and Jupyter are optional.

Start at the repository root. Copy the blocks on a page in order, or open the linked script and run it section by section. Start each topic in a fresh workspace. To run the Pacific example in full, enter

```matlab
setup_extremetracker
walk_14_pacific
```

The [style helper](../walkthrough_style.m) sets up axes, [color palettes](palettes/LICENSE.txt) and PNG export. The plotting commands appear in each walkthrough. Figures are saved to `examples/output/matlab`. The shorter `example_*.m` functions remain available for [quick runs](../README.md#short-examples).

To export the six figures for the Pacific, Southern Ocean and North Atlantic examples on macOS or Linux, run the following command from the repository root.

```sh
matlab -nodisplay -batch "setup_extremetracker; render_matlab_examples([], [14 15 16])"
```

The [export function](../render_matlab_examples.m) runs the scripts in separate workspaces. Replace `[]` with a folder path to change the destination. Use `render_matlab_examples()` for the 32 figures with bundled inputs. After [preparing the Tasman Sea files](07_tasman.md), use `render_matlab_examples([],1:17)` for all 37.
