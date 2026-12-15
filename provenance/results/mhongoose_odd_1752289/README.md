# MHONGOOSE intrinsic forces and emitter samples

[Design](../mhongoose_differences/README.md) and
[implementation](../../tools/mhongoose_odd.py). Grammar array 1752289
completed on grammar007 and grammar008. The six tasks took 126 to
197 seconds each. The source arrays come from jobs 1751832 and 1752108.
Rows 0, 1, and 2 use the infrared centre for NGC 7424, ESO 300-G014,
and ESO 302-G014. Rows 3, 4, and 5 use the published dynamical centre
in the same order.

Each task checks the original mass and force contracts. Each gas map
has four field calculations from two stellar normalizations and two
force meshes. On the 250 pc mesh at stellar M/L 0.5 the QUMOND minus
NFW acceleration bends reproduce the stored values for both frames.
At the infrared centres all new Newtonian samples agree with the
weighted gas and stellar solutions at both resolutions. Independent
interpolation of the disc plane reproduces the ray values. The
individual task manifests include samples.npz in the original
/gpfs/kjhan/RAR_QUMOND/analysis/mhongoose_odd_1752289_INDEX/products
directories. The repository holds the mass tables, run settings, and
checksums. All tasks ran without snapshots or measured velocities.
