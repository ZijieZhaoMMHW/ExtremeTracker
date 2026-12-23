# MATLAB and Julia validation

This report covers the 0.2.0 revision tested with Julia 1.12.3 and MATLAB R2020a on macOS. The [package test log](../validation/reports/pkg.txt) records 2,194 passing assertions. Larger data comparisons run separately from package tests.

## Event identity

We compare one-based, column-major indices after converting MATLAB structs and cell arrays to Julia vectors. Exact comparisons preserve track order, day order, within-day cell order, and split and origin metadata. A second comparison sorts the full voxel sets independently of event labels. It catches assignments that produce identical event counts but different memberships.

The 400 × 160 × 731 input has 1,823,266 finite positive cells. The reference uses the original longitude wrapping rule on this regional subset. These are regression results. Applying periodic boundaries to a regional grid can join unrelated edges.

| Method | Retained events | Checks |
|---|---:|---|
| [Daily overlap](../validation/reports/real_metrics.txt) | 4,277 | Exact agreement on all seven track fields, full partitions and 731 × 7 audit entries. Minimum daily area 4 cells, link threshold 0.5 |
| [Direct 6-neighbor](../validation/reports/direct_real.txt) | 5,118 | Exact days, indices, daily counts and partitions from 5,166 unfiltered components |
| [Direct 26-neighbor](../validation/reports/direct_real.txt) | 4,573 | Exact days, indices, daily counts and partitions from 4,618 unfiltered components |

All three use a five-day minimum. Direct methods join contiguous paths. The overlap method retains identities through splits and merges. See [the six-day example](../notebooks/08_direct_motion.ipynb) for a case where the definitions diverge. Compact tests include 19 overlap masks, eight direct masks under both connectivities, eight regular 4-D masks, five LLC masks, and repeated time labels.

## Boundary tests

| Grid | Positive cases | Negative cases | Additional control |
|---|---:|---:|---|
| Regular 4-D | 27 | 98 | Latitude endpoints remain separate |
| LLC90 | 62,190 | 27,640 | Matching interior i,j on consecutive tiles remain separate |

The [MATLAB validation log](../validation/reports/boundaries.txt) records each completed offset. The regular test exhausts all 125 combinations of latitude, depth and time offsets from −2 to +2 at the longitude seam. The LLC test checks every [horizontal pair](../data/llc_grid/README.md) against the independent spherical-vertex list. Each pair is evaluated at nine adjacent depth and time offsets and at four signed two-step gaps. Sixteen batches isolate each pair from all other active pairs within and across tiles. For each batch, both [MATLAB](../validation/matlab/validate_boundaries.m) and [Julia](../validation/validate_seams.jl) check every active index and its component against the analytic partition. Julia also checks MATLAB's recorded component counts.

The [archived event replay](../notebooks/10_archived_events.ipynb) preserves the full horizontal grid. Regular event 1154 spans days 33–38 and depth indices 40–43. LLC event 18 spans days 1–12 and depth indices 6–8. Both programs reconstructed all [210 and 429 voxels](../validation/reports/events.txt), including their daily groupings. These small extracts test reconstruction of existing tracks. They cannot establish whole-archive detection accuracy. To rebuild them, run [extract_events.py](../validation/extract_events.py) with the regular and LLC sparse NetCDF archives as positional arguments. It requires Python, NumPy, SciPy and netCDF4.

## Smoothing and normalization

The KNN fixture compares every ordered neighbor list and missing-aware mean, including a pole, a seam and dry targets. The original global angular-window example compares neighbor order, binary presence, fractions and thresholded masks on 144 × 72 cells.

On the 230-day Tasman Sea event, spatial extrapolation was explicitly disabled for the native Julia and upstream MATLAB comparison. Both returned the same unscaled radius of 3,433.2448136423586 km. For each mode, we checked 2,300,000 daily values, 50,000 time-normalized values, unit grids, NaNs and zeros.

| Mode | Maximum daily error (°C) | Maximum stage error (°C) | NaN / zero mismatches |
|---|---:|---:|---:|
| 0, event footprint | 4.95 × 10⁻¹⁴ | 2.51 × 10⁻¹⁴ | 0 / 0 |
| 1, surrounding field | 1.06 × 10⁻¹³ | 7.19 × 10⁻¹⁴ | 0 / 0 |

The native outputs agree within floating-point tolerance. They differ at the last digits. The [field report](../validation/reports/tasman_fields.csv) includes the number of unequal finite values, MAE, RMSE and maximum relative error for nonzero reference values. Relative error can be large near zero. Tests require the same NaN locations and use an absolute tolerance of 1e−10 and relative tolerance of 1e−11, with 1e−12 relative for radii. Additional tests exercise longitude unwrapping, a nondefault sample count, a positive buffer, singleton days, a zero radius and contact at a vertex. Degenerate triangulations on other grids can admit multiple diagonals.

The [linear extrapolation round trip](../validation/reports/linear.txt) checks all five outputs for both flags with exact equality, treating matched NaNs as equal. This mode invokes the original MATLAB routine from Julia. It validates data exchange with that backend. It supplies no independent Julia implementation of MATLAB's boundary gradients.

## Reproduce

1. Run `julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'` at the package root. The small fixtures require no MATLAB installation.
2. To regenerate reference files, fetch the [Tasman data](tasman_sea_example.md) and run `setup_extremetracker; run_references(true)` in MATLAB. Use `run_references(false)` for the smaller suite. The drivers refresh files under `test/fixtures` and put large outputs in ignored `validation/results`.
3. Run the commands below in a terminal at the root. The last test needs MATLAB on PATH or `MATLAB_BIN` set to its executable.

```sh
julia --project=. validation/validate_real.jl
julia --project=. validation/validate_direct_real.jl
julia --project=. validation/validate_seams.jl
julia --project=. validation/validate_tasman_spn.jl --recompute
julia --project=. validation/validate_linear.jl
```

Historical outputs including the raw-NaN run are available in [the earlier revision](https://github.com/ZijieZhaoMMHW/ExtremeTracker/tree/29c498dfbe26b86329fbf2ea034880692c968579/validation/results). The current overlap implementation rejects nonbinary input. The historical raw run does not represent the finite-positive definition.
