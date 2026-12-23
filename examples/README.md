# Paired examples

From the repository root run `julia --project=. examples/example_connected.jl`. In MATLAB run `setup_extremetracker` once, then `example_connected`. Each example opens its own figure. Set the final display argument to `false` to run just the calculations.

To export a figure without opening the MATLAB desktop or any figure windows on macOS or Linux, run this command from the project root.

```sh
matlab -nodisplay -batch "setup_extremetracker; set(groot,'DefaultFigureVisible','off'); example_pacific(true); print(gcf,'pacific.png','-dpng','-r200')"
```

The [panel settings](private/example_panel.m) use MATLAB's default font and apply only to the example axes.

| Task | Julia script | MATLAB script | What to inspect |
|---|---|---|---|
| Daily overlap | [example_3d.jl](example_3d.jl) | [example_3d.m](example_3d.m) | Finite-positive mask, 731 days, five-day filter, 4,277 events |
| Direct 3-D paths | [example_connected.jl](example_connected.jl) | [example_connected.m](example_connected.m) | A diagonal crossing from 330° to 0° |
| Regular 4-D | [example_4d_lonlat.jl](example_4d_lonlat.jl) | [example_4d_lonlat.m](example_4d_lonlat.m) | Simultaneous longitude, latitude, depth and day changes |
| LLC 4-D | [example_4d_llc.jl](example_4d_llc.jl) | [example_4d_llc.m](example_4d_llc.m) | One pair from the actual grid |
| Archived 4-D events | [example_replay.jl](example_replay.jl) | [example_replay.m](example_replay.m) | In MATLAB run `example_replay('lonlat')` and `example_replay('llc')` |
| Wet-center smoothing | [example_smoothing.jl](example_smoothing.jl) | [example_smoothing.m](example_smoothing.m) | Window versus spherical KNN near a pole |
| Full Tasman event | [example_tasman_spn.jl](example_tasman_spn.jl) | [example_tasman_spn.m](example_tasman_spn.m) | Run `python3 examples/fetch_tasman.py` first. MATLAB accepts flag 0 or 1 |
| [Coastal smoothing](../notebooks/13_atlantic_neighbors.ipynb) | [example_atlantic.jl](example_atlantic.jl) | [example_atlantic.m](example_atlantic.m) | Reproduce a saved surface fraction and inspect one coastal neighborhood. |
| [Eastern tropical Pacific](../notebooks/14_pacific_tracks.ipynb) | [example_pacific.jl](example_pacific.jl) | [example_pacific.m](example_pacific.m) | Track the same 61-day field by daily overlap and direct connectivity. |
| [Southern Ocean date line](../notebooks/15_dateline_tracks.ipynb) | [example_volume.jl](example_volume.jl) | [example_volume.m](example_volume.m) | Use the dateline argument |
| [Subsurface North Atlantic](../notebooks/16_llc_tracks.ipynb) | [example_volume.jl](example_volume.jl) | [example_volume.m](example_volume.m) | Use the llc argument |
| [Australian heatwave](../notebooks/17_australia_era5.ipynb) | [example_australia.jl](example_australia.jl) | [example_australia.m](example_australia.m) | Replay 13 days of ERA5 air temperature and sample a moving disk out to 2R. |

The [case guide](../docs/field_cases.md) includes complete commands, data scope and expected results.

Each example has a corresponding [visual walkthrough](../notebooks/README.md). MATLAB and Julia use one-based indices. Reported day numbers are relative to the input unless an archive origin or explicit time mapping is provided.
