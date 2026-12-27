# Interactive examples

For the same 17 topics in MATLAB, see the [illustrated walkthroughs](../examples/matlab/README.md). Each code cell has a corresponding MATLAB section. Both versions share the same explanations and show figures in the same order.

Browse the [local HTML gallery](gallery.html) after cloning, or select any notebook below on GitHub. Each notebook contains its own inputs or links to the required data. The [execution report](execution_report.json) covers 109 code cells and 34 figure outputs. Each figure is also available in [PNG and PDF](figures). The [animation check](animation_qa.json) records 230 frames at 500 ms per frame for each Tasman GIF.

Start with the [seven real-data walkthroughs](../docs/field_cases.md) below. Open the [offline track explorer](explorer.html) locally to step through days in notebooks 12–14.

| Julia notebook | Question | Required inputs | MATLAB |
|---|---|---|---|
| [01 · Tracking concepts](01_tracking_concepts.ipynb) | How does a split or merge affect a track? | Included fixtures | [Guide 01](../examples/matlab/01_overlap.md) |
| [02 · A 731-day field](02_real_3d.ipynb) | How many surface events persist for at least five days? | Included surface data | [Guide 02](../examples/matlab/02_surface.md) |
| [03 · Regular 4-D](03_regular_4d.ipynb) | Which depth and time offsets can cross a longitude seam? | Included fixtures | [Guide 03](../examples/matlab/03_lonlat.md) |
| [04 · LLC90 seams](04_llc_seams.ipynb) | How are the 6,910 horizontal contacts oriented and tested? | Included topology | [Guide 04](../examples/matlab/04_llc.md) |
| [05 · Tasman Sea](05_tasman_sea_spn.ipynb) | How does the 230-day event evolve in geographic and normalized coordinates? | [Five original files](../data/tasman_sea/README.md) | [Guide 05](../examples/matlab/05_tasman.md) |
| [06 · Motion across 0°](06_direct_motion.ipynb) | What changes when a moving footprint has no day-to-day overlap? | Included fixtures | [Guide 06](../examples/matlab/06_motion.md) |
| [07 · Spherical KNN](07_knn_smoothing.ipynb) | Which wet neighbors influence a coastal or high-latitude center? | Included fixtures | [Guide 07](../examples/matlab/07_smoothing.md) |
| [08 · Archived 4-D events](08_archived_events.ipynb) | Do two real events stay connected across storage boundaries? | Included compact extracts | [Guide 08](../examples/matlab/08_replay.md) |
| [09 · Corner contacts](09_corner_contacts.ipynb) | Which tracks need vertex-only connections? | Included topology | [Guide 09](../examples/matlab/09_contacts.md) |
| [10 · A disk across 0°](10_spn_dateline.ipynb) | How does a source buffer affect values near the disk rim? | Included fixtures | [Guide 10](../examples/matlab/10_buffer.md) |
| [11 · Coastal smoothing](11_atlantic_neighbors.ipynb) | Reproduce a saved surface fraction and inspect one coastal neighborhood. | [Included data](../data/cases) | [Guide 11](../examples/matlab/11_atlantic.md) |
| [12 · Eastern tropical Pacific](12_pacific_tracks.ipynb) | Track the same 61-day field by daily overlap and direct connectivity. | [Included data](../data/cases) | [Guide 12](../examples/matlab/12_pacific.md) |
| [13 · Southern Ocean date line](13_dateline_tracks.ipynb) | Recover three events and rotate the grid to check longitude wrapping. | [Included data](../data/cases) | [Guide 13](../examples/matlab/13_dateline.md) |
| [14 · Subsurface North Atlantic](14_llc_tracks.ipynb) | Recover four native LLC events and trace a contact between tiles 3 and 11. | [Included data](../data/cases) | [Guide 14](../examples/matlab/14_llc.md) |
| [15 · Australian heatwave](15_australia_era5.ipynb) | Replay 13 days of ERA5 air temperature and sample a moving disk out to 2R. | [Included data](../data/cases) | [Guide 15](../examples/matlab/15_australia.md) |
| [16 · Southern Ocean overlap](16_dateline_overlap.ipynb) | Separate two tracks inside one connected event. | [Included data](../data/cases) | [Guide 16](../examples/matlab/16_dateline_overlap.md) |
| [17 · North Atlantic LLC overlap](17_llc_overlap.ipynb) | Follow a track across a seam and repeat with the tiles disconnected. | [Included data](../data/cases) | [Guide 17](../examples/matlab/17_llc_overlap.md) |

## Three-dimensional comparisons

Follow the largest connected event in the [Southern Ocean](animations/16_dateline_overlap.gif) and the [North Atlantic](animations/17_llc_overlap.gif). The animations show each occupied day of that event at 600 ms per frame. Each block marks a cell center. The top plane projects the shallowest occupied cell in each column. The projection can hide a second track at depth.

The GIFs ship with both walkthroughs. To regenerate them from the repository root, instantiate the Julia package and install Pillow in your Python environment.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
python3 -m pip install "Pillow>=10.1"
python3 notebooks/build_volume_animations.py
```

The [Julia script](volume_frames.jl) runs both methods on the full bundled masks, checks complete voxel membership, and extracts the largest event. The [renderer](build_volume_animations.py) uses the saved coordinates without spatial interpolation. It checks every decoded frame against its source and updates the [animation checks](animation_qa.json).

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

The full-data MATLAB checks in 02 and 05 run when their large reference files are present. Follow the [validation guide](../docs/validation_report.md) to regenerate them. Other readers can run the Julia analyses and use the [recorded results](../validation/reports). The compact MATLAB fixtures travel with the repository.

## Keep the two versions in sync

Edit the English text and Julia cells in the numbered `.jl` file. Edit the matching `%%` sections in [the MATLAB scripts](../examples/matlab/code). Keep each step title and output filename identical. Rebuild and execute the notebooks as above, then run `python3 notebooks/build_walkthroughs.py` to regenerate the MATLAB pages. To refresh MATLAB images, run `setup_extremetracker` and `render_matlab_examples('examples/matlab/figures',1:17)` from the root with the Tasman files available.

Run `python3 notebooks/build_walkthroughs.py --check` to compare the published pages and notebooks with their sources and check the figure links. This check does not rerun the calculations.
