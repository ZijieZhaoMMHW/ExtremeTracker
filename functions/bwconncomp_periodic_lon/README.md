# bwconncomp_periodic_lon

Extract periodic image or space-time components.

For a single image use 8 neighbors. The order of concatenated daily patches matches the local helper in mhwtrack. For time volumes use 6 or 26 neighbors, with periodic longitude and bounded latitude and time. MATLAB drops trailing singleton axes, so explicitly pass 6 or 26 for a single-day volume. Inspect NumObjects and PixelIdxList.

[Julia](julia/bwconncomp_periodic_lon.jl) · [MATLAB](matlab/bwconncomp_periodic_lon.m) · [Example](../../notebooks/08_direct_motion.ipynb) · [Tests](../../test/test_direct.jl)
