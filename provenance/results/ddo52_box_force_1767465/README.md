# DDO 52 periodic box-size comparison

Grammar job 1767465 completed in 2 min 33 s with exit code 0 and peak
RSS 14,833,108 KiB. The archived calculation at revision 16536023 uses
the natural- and robust-weighted observed H I mass maps, the same stellar
map, disc scale heights, and physical source on two uniform periodic
meshes. The side lengths are 64 and 128 kpc, with 0.25 kpc cells in both
cases. The calculation solves the Newtonian and QUMOND fields with the
periodic reference operator. The density and speed unit conversions and
analytic vertical cell integration follow the frozen DDO 52 pipeline.
No observed rotation speeds, simulation snapshots, or backups enter the
calculation.

For each H I map, nine stellar-to-halo offsets and concentration pairs
are evaluated for NFW and DC14. For the same mass map and halo case the
QUMOND-minus-halo log-acceleration bend has the same negative sign in
all 36 comparisons. The largest change between the two boxes is
0.0002053 dex. The nearest gap to zero is -0.04306 dex in the 128 kpc
robust-map NFW cases. Across the 12 sampled radii, the largest fractional
change in QUMOND inward acceleration is 0.2008% for the natural map and
0.1856% for the robust map. The corresponding three-ring QUMOND bends
change from -0.04378256 to -0.04359887 dex and from -0.03527696 to
-0.03521055 dex, respectively.

The result tests finite periodic box sensitivity for the specified
source, heights, ring statistic and halo prescriptions. The 64-versus-
128 kpc difference is not an error bound relative to isolated
boundaries, an uncertainty for other baryonic geometries, or evidence
that either physical theory fits the observed velocities. The prior
128/256/512 grid comparison varied resolution at fixed 64 kpc box.
The present comparison changes box size at fixed physical cell width.

Reproduce `summary.json` using `python3 summarize.py` from this archive.
The original job and input checksums are retained in `results.sha256`,
which refers to the full original job layout under
`/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_box_force_1767465`. The new
`archive.sha256` verifies this compact copy from the repository root.
