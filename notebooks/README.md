# Interactive examples

Browse the [local HTML gallery](gallery.html) after cloning, or select any notebook below on GitHub. Each notebook contains its own inputs or links to the required data. The [execution report](execution_report.json) covers 77 code cells and 36 figure outputs. Each figure is also available in [PNG and PDF](figures). The [animation check](animation_qa.json) records 230 frames at 500 ms per frame for each Tasman GIF.

Start with the [five real-data walkthroughs](../docs/field_cases.md) below. Open the [offline track explorer](explorer.html) locally to step through days in notebooks 14–16.

| Notebook | Question | Required inputs |
|---|---|---|
| [01 · Tracking concepts](01_tracking_concepts.ipynb) | How does a split or merge affect a track? | Included fixtures |
| [02 · A 731-day field](02_real_3d.ipynb) | How many surface events persist for at least five days? | Included surface data |
| [03 · Regular 4-D](03_regular_4d.ipynb) | Which depth and time offsets can cross a longitude seam? | Included fixtures |
| [04 · LLC90 seams](04_llc_seams.ipynb) | How are the 6,910 horizontal contacts oriented and tested? | Included topology |
| [05 · Smoothing and SPN](05_auxiliary_spn.ipynb) | Where do the MATLAB and Julia fields differ numerically? | Included fixtures |
| [06 · Validation and timing](06_validation_performance.ipynb) | Are cell assignments conserved each day? | Included surface data and reports |
| [07 · Tasman Sea](07_tasman_sea_spn.ipynb) | How does the 230-day event evolve in geographic and normalized coordinates? | [Five original files](../data/tasman_sea/README.md) |
| [08 · Motion across 0°](08_direct_motion.ipynb) | What changes when a moving footprint has no day-to-day overlap? | Included fixtures |
| [09 · Spherical KNN](09_knn_smoothing.ipynb) | Which wet neighbors influence a coastal or high-latitude center? | Included fixtures |
| [10 · Archived 4-D events](10_archived_events.ipynb) | Do two real events stay connected across storage boundaries? | Included compact extracts |
| [11 · Corner contacts](11_corner_contacts.ipynb) | Which tracks need vertex-only connections? | Included topology |
| [12 · A disk across 0°](12_spn_dateline.ipynb) | How does a source buffer affect values near the disk rim? | Included fixtures |
| [13 · Coastal smoothing](13_atlantic_neighbors.ipynb) | Reproduce a saved surface fraction and inspect one coastal neighborhood. | [Included data](../data/cases) |
| [14 · Eastern tropical Pacific](14_pacific_tracks.ipynb) | Track the same 61-day field by daily overlap and direct connectivity. | [Included data](../data/cases) |
| [15 · Southern Ocean date line](15_dateline_tracks.ipynb) | Recover three events and rotate the grid to check longitude wrapping. | [Included data](../data/cases) |
| [16 · Subsurface North Atlantic](16_llc_tracks.ipynb) | Recover four native LLC events and trace a contact between tiles 3 and 11. | [Included data](../data/cases) |
| [17 · Australian heatwave](17_australia_era5.ipynb) | Replay 13 days of ERA5 air temperature and sample a moving disk out to 2R. | [Included data](../data/cases) |

## Figure settings

[The shared Makie theme](plot_style.jl) controls label sizes, frame widths, inward ticks and panel spacing. The maps label longitude and latitude in degrees on the outer axes. Coordinates on a normalized disk are relative to the radius defined in that example. For a larger view, open a PNG from the gallery or use its PDF link.

## Reproduce

Use Julia 1.12 for the pinned notebook environment. From the repository root run the following commands. Skip the download when using `MHW_TASMAN_DATA_DIR` or working only with the other examples.

```sh
julia --project=. notebooks/setup.jl
python3 -m pip install -r notebooks/requirements.txt
python3 examples/fetch_tasman.py
python3 notebooks/execute_notebooks.py
```

To run a single notebook, append its basename to the final command. To work interactively, start JupyterLab and select a Julia kernel. The paired `.jl` source files use cell markers. After editing them, `python3 notebooks/build_notebooks.py` rebuilds all notebooks and clears saved output. Execute them again to populate the outputs and HTML pages. The exported HTML links to the animations directory, so keep that directory with the gallery.

The full-data MATLAB checks in 02 and 07 run when their large reference files are present. Follow the [validation guide](../docs/validation_report.md) to regenerate them. Other readers can run the Julia analyses and use the [recorded results](../validation/reports). The compact MATLAB fixtures travel with the repository.
