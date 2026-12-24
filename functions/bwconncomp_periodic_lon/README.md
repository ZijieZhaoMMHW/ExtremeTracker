# bwconncomp_periodic_lon

Extract periodic image or space-time components.

For a single image use 8 neighbors. The order of concatenated daily patches matches the local helper in mhwtrack. For time volumes use 6 or 26 neighbors, with periodic longitude and bounded latitude and time. MATLAB drops trailing singleton axes, so explicitly pass 6 or 26 for a single-day volume. Inspect NumObjects and PixelIdxList.

[Julia](julia/bwconncomp_periodic_lon.jl) · [MATLAB](matlab/bwconncomp_periodic_lon.m) · [MATLAB walkthrough](../../examples/matlab/06_motion.md) · [Julia notebook](../../notebooks/06_direct_motion.ipynb) · [Tests](../../test/test_direct.jl)

## Real-data walkthrough

[Eastern tropical Pacific](../../notebooks/12_pacific_tracks.ipynb) · Track the same 61-day field by daily overlap and direct connectivity. [Julia](../../examples/example_pacific.jl) · [MATLAB walkthrough](../../examples/matlab/12_pacific.md) · [MATLAB code](../../examples/example_pacific.m)
