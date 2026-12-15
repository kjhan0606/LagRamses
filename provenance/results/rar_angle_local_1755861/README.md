# Midplane local vector control

Grammar 1755861 at c69837d reconstructs each unrotated and gas-only quarter-turn Newtonian field on the 256³ grid and checks its mean against the original archives. At each of 64 midplane rays we multiply the inward Newtonian component by the simple nu factor computed from the full in-plane Newtonian magnitude. The vertical force vanishes in the reflection plane. We then average over rays and report log10 of the ratio between orientations. Applying nu after averaging would erase all orientation dependence by construction.

This control contains nonlinear averaging and excludes the second Poisson solution. Differences from the solved response can include discretization and interpolation effects. Both results use identical maps and azimuth sampling.

[Local control](products/local.csv)
