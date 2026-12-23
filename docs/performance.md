# Local timing measurements

Run `julia --project=. benchmark/benchmark_tracking.jl .` from the package root to include the real 731-day input. Without the final argument the script runs only the synthetic 4-D cases. Each workload is compiled first, then measured three times with garbage collection before each call. Input loading and plotting are excluded.

| Julia workload | Shape | Median time | Cumulative allocation per call | Retained events |
|---|---|---:|---:|---:|
| Daily overlap, four-cell minimum | 400 × 160 × 731 | 5.541 s | 3,235.7 MB | 4,277 |
| Direct, 26 neighbors | 400 × 160 × 731 | 0.646 s | 176.3 MB | 4,573 |
| Regular grid | 60 × 30 × 5 × 12 | 2.49 ms | 1.72 MB | 1,014 |
| Sparse LLC90 | 90 × 90 × 13 × 3 × 12 | 12.52 ms | 7.40 MB | 4,805 |

[Recorded medians](../validation/reports/benchmark.txt) use decimal MB. Cumulative allocation includes memory freed within the call. The LLC workload samples 5,000 linear indices with replacement and removes duplicates. Both synthetic 4-D workloads retain single-day events. Their inputs and densities differ.

The [separate full-data comparison](../validation/reports/real_metrics.txt) timed one call including the ownership audit at 2.03 s for Julia and 115.66 s for MATLAB. Julia ran natively on ARM64, MATLAB R2020a ran under x86_64 compatibility, and other processes varied between runs. These timings characterize local workflows. They do not establish a general language speed ratio. [Tasman timings](../validation/reports/tasman_metrics.txt) can include Julia compilation on the first invocation.
