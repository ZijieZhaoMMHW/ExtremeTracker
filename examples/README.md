# Paired examples

From the repository root run `julia --project=. examples/example_connected.jl`. In MATLAB run `setup_extremetracker` once, then `example_connected`. Open a new figure between MATLAB examples. Their optional display argument accepts false for headless runs.

| Task | Julia script | MATLAB script | What to inspect |
|---|---|---|---|
| Daily overlap | [example_3d.jl](example_3d.jl) | [example_3d.m](example_3d.m) | Finite-positive mask, 731 days, five-day filter, 4,277 events |
| Direct 3-D paths | [example_connected.jl](example_connected.jl) | [example_connected.m](example_connected.m) | A diagonal crossing from 330° to 0° |
| Regular 4-D | [example_4d_lonlat.jl](example_4d_lonlat.jl) | [example_4d_lonlat.m](example_4d_lonlat.m) | Simultaneous longitude, latitude, depth and day changes |
| LLC 4-D | [example_4d_llc.jl](example_4d_llc.jl) | [example_4d_llc.m](example_4d_llc.m) | One pair from the actual grid |
| Archived 4-D events | [example_replay.jl](example_replay.jl) | [example_replay.m](example_replay.m) | In MATLAB run `example_replay('lonlat')` and `example_replay('llc')` |
| Wet-center smoothing | [example_smoothing.jl](example_smoothing.jl) | [example_smoothing.m](example_smoothing.m) | Window versus spherical KNN near a pole |
| Full Tasman event | [example_tasman_spn.jl](example_tasman_spn.jl) | [example_tasman_spn.m](example_tasman_spn.m) | Run `python3 examples/fetch_tasman.py` first. MATLAB accepts flag 0 or 1 |

Each example has a corresponding [visual walkthrough](../notebooks/README.md). MATLAB and Julia use one-based indices. Reported day numbers are relative to the input unless an archive origin or explicit time mapping is provided.
