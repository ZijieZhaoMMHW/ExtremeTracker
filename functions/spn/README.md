# spn

Compare surface events using a common polar disk and five lifetime stages.

[Julia source](julia/spn.jl) · [MATLAB source](matlab/spn.m) · [Julia example](../../examples/example_tasman_spn.jl) · [MATLAB example](../../examples/example_tasman_spn.m) · [MATLAB walkthrough](../../examples/matlab/05_tasman.md) · [Julia notebook](../../notebooks/05_tasman_sea_spn.ipynb) · [Tests](../../test/test_auxiliary.jl)

## Julia

```julia
r, daily, norm, x, y = spn(tracks, lon, lat, anomaly, 0; res=100, extrap_method=:none)
```

## MATLAB

```matlab
[r,daily,norm,x,y] = spn(tracks,lon,lat,anomaly,0,1,100,'none',0);
```

## Interpretation

The first anomaly slice is the earliest event day. Longitude is unwrapped around the first occupied cell of each day. The radial scale uses the largest daily cell-to-center distance over the whole lifetime, in km. The returned x and y arrays are unit-disk coordinates. Daily grids are grouped by event. Normalized fields have axes radius × angle × stage × event, with one extra singleton in Julia. Flag 0 zeroes the compact footprint exterior. Flag 1 retains the environmental field.

Optional arguments after the flag are radius_factor, res, extrap_method and buffer_km. Defaults are 1, 100, none and 0. A positive buffer extends the interpolation source domain only. A zero-radius event samples its occupied cell. A one-day event repeats its field five times.

The bundled MATLAB spn_reference preserves the upstream linear default. Both public spn front ends default to none. For linear extrapolation Julia invokes MATLAB in batch mode via MATLAB_BIN, optionally with MATLAB_ARCH. See [the full walkthrough](../../docs/tasman_sea_example.md) and [the 0° crossing](../../notebooks/10_spn_dateline.ipynb).

[Comparison protocol and results](../../docs/validation_report.md)

## Real-data walkthrough

[Australian heatwave](../../notebooks/15_australia_era5.ipynb) · Replay 13 days of ERA5 air temperature and sample a moving disk out to 2R. [Julia](../../examples/example_australia.jl) · [MATLAB walkthrough](../../examples/matlab/15_australia.md) · [MATLAB code](../../examples/example_australia.m)
