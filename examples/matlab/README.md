# MATLAB walkthroughs

[ExtremeTracker](../../README.md) · [Function reference](../../functions/README.md) · [Julia notebooks](../../notebooks/README.md)

## Why do 19 tracks and six events cover the same ocean?

Open the repository root in MATLAB and run these lines. The [Pacific input](../../data/cases/README.md) is included.

```matlab
setup_extremetracker
p = example_pacific();
disp([numel(p.overlap) numel(p.direct)])
assert(isequal(p.byDay>0,p.byPath>0))
```

![Pacific heatwave footprints in May and June 1997. The top row uses daily overlap and the lower row uses connected components.](figures/14_pacific.png)

Look at **9 June** in the middle column. Daily overlap preserves several track identities after patches meet. Following connected paths through space and time puts those patches in one event. Both methods retain the same **199,070 cell-days**. [Trace the 19 tracks into six groups](14_pacific.md) or [check the daily cell counts](06_audit.md).

## Real events and observations

Each walkthrough includes a figure, runnable MATLAB code and a check on the result. The example numbers follow the [Julia notebook index](../../notebooks/README.md). You can read every example on GitHub and run 16 of them with the files in this repository. Only **07** requires a [separate data download](07_tasman.md).

| MATLAB walkthrough | What to try | MATLAB code | Julia |
|---|---|---|---|
| [14 · Eastern tropical Pacific](14_pacific.md) | Compare 19 overlap tracks with six connected events | [example_pacific.m](../example_pacific.m) | [Notebook](../../notebooks/14_pacific_tracks.ipynb) |
| [15 · Southern Ocean date line](15_dateline.md) | Rotate the grid and compare all 9,937 occupied cells | [example_volume.m](../example_volume.m) | [Notebook](../../notebooks/15_dateline_tracks.ipynb) |
| [16 · Subsurface North Atlantic](16_llc.md) | Find a track that crosses tiles 3 and 11 | [example_volume.m](../example_volume.m) | [Notebook](../../notebooks/16_llc_tracks.ipynb) |
| [13 · Western North Atlantic coast](13_atlantic.md) | Find the neighbors that change a coastal decision | [example_atlantic.m](../example_atlantic.m) | [Notebook](../../notebooks/13_atlantic_neighbors.ipynb) |
| [17 · Australian heatwave](17_australia.md) | Locate the peak in a 13-day ERA5 record | [example_australia.m](../example_australia.m) | [Notebook](../../notebooks/17_australia_era5.ipynb) |
| [07 · Tasman Sea SST anomalies](07_tasman.md) | Compare two ways to sample 230 days of anomalies | [example_tasman_spn.m](../example_tasman_spn.m) | [Notebook](../../notebooks/07_tasman_sea_spn.ipynb) |

## Tracking, boundaries and checks

| MATLAB walkthrough | What to try | MATLAB code | Julia |
|---|---|---|---|
| [01 · Splits and mergers](01_overlap.md) | Follow two identities through a merger | [example_overlap.m](../example_overlap.m) | [Notebook](../../notebooks/01_tracking_concepts.ipynb) |
| [02 · 731 days of surface heatwaves](02_surface.md) | Build a finite-positive mask and reproduce 4,277 tracks | [example_3d.m](../example_3d.m) | [Notebook](../../notebooks/02_real_3d.ipynb) |
| [08 · Motion across 0°](08_motion.md) | Compare overlap, 6 neighbors and 26 neighbors | [example_connected.m](../example_connected.m) | [Notebook](../../notebooks/08_direct_motion.ipynb) |
| [06 · Daily ownership and duration](06_audit.md) | Account for all 61 discarded cell-days | [example_audit.m](../example_audit.m) | [Notebook](../../notebooks/06_validation_performance.ipynb) |
| [03 · 4-D longitude crossing](03_lonlat.md) | Change longitude, latitude, depth and day in one step | [example_4d_lonlat.m](../example_4d_lonlat.m) | [Notebook](../../notebooks/03_regular_4d.ipynb) |
| [04 · A single LLC90 seam](04_llc.md) | Decode a pair of native horizontal indices | [example_4d_llc.m](../example_4d_llc.m) | [Notebook](../../notebooks/04_llc_seams.ipynb) |
| [11 · LLC90 corner contacts](11_contacts.md) | Separate edge contacts from vertex-only pairs | [example_contacts.m](../example_contacts.m) | [Notebook](../../notebooks/11_corner_contacts.ipynb) |
| [10 · Two archived 4-D events](10_replay.md) | Recover original day and layer numbers | [example_replay.m](../example_replay.m) | [Notebook](../../notebooks/10_archived_events.ipynb) |

## Smoothing and spatial normalization

| MATLAB walkthrough | What to try | MATLAB code | Julia |
|---|---|---|---|
| [09 · Spherical KNN](09_smoothing.md) | Inspect the nearest wet centers at 75°N | [example_smoothing.m](../example_smoothing.m) | [Notebook](../../notebooks/09_knn_smoothing.ipynb) |
| [05 · Event boundaries in SPN](05_normalization.md) | Compare event-only and surrounding fields | [example_normalization.m](../example_normalization.m) | [Notebook](../../notebooks/05_auxiliary_spn.ipynb) |
| [12 · SPN interpolation buffer](12_buffer.md) | Change the source region while holding the radius fixed | [example_buffer.m](../example_buffer.m) | [Notebook](../../notebooks/12_spn_dateline.ipynb) |

## Run the examples

The examples were tested with MATLAB R2020a. Tracking uses Image Processing Toolbox. The original window smoother uses `nanmean` from Statistics and Machine Learning Toolbox. Julia and Jupyter are optional.

Run `setup_extremetracker` once per MATLAB session from the repository root. Follow one page at a time. Each page starts from its own inputs. For calculations only, use the final display argument, for example `v = example_volume('llc',false)`.

To save just the Pacific, Southern Ocean and North Atlantic tracking figures on macOS or Linux, run this command in a terminal from the repository root.

```sh
matlab -nodisplay -batch "setup_extremetracker; render_matlab_examples([], [14 15 16])"
```

The [export function](../render_matlab_examples.m) writes to `examples/output/matlab`. Replace `[]` with a folder path to choose a different destination. To export all bundled examples, call `render_matlab_examples()`. After [preparing the Tasman Sea files](07_tasman.md), call `render_matlab_examples([],1:17)` for all 19 figures. Examples 07 and 10 produce two figures each.
