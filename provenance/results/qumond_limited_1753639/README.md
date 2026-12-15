# Positive child states in evolving QUMOND with a seeded black hole

Grammar build 1753629 at 83ec68a, paired run 1753639 at 8d03f3b and audit 1753641 at dc0cb1a completed. Both eight-step synthetic runs at initial scale factor 0.4 used a baryonic gas peak, live stellar sources and one preloaded black hole. Only sink_AGN differed. No snapshots or backups were produced. The original manifests refer to /gpfs/kjhan/RAR_QUMOND/runs/qumond_seed_limited_1753629. The run logs there passed their hashes. The [audit](audit/summary.json) includes both independent particle projections, remap diagnostics and source accounting.

At zero-based step 2 the pre-remap gas table with AGN heat off was byte-identical to the table from failed run 1753155. Each new run limited 11 of 23 octets. The other 12 kept minmod. Every gas leaf had positive internal energy after each mesh change, with a minimum of about 6.05e-11 in code units. See [the separate kernel replay](../qumond_child_limit_1753600/README.md). All 18 gas fields passed local conservation checks. Each case formed eight stellar particles. The maximum total mass discrepancy including radiated mass was 2.23e-15 or less. In the enabled case primordial stellar and AGN heat both arrived at steps 5, 6 and 7, after the mesh changes.

| Step | New / removed grids | Relative RMS acceleration change | Earlier constant interpolation |
| --- | --- | ---: | ---: |
| 0 | 0 / 6 | 10.12% | 10.12% |
| 1 | 0 / 28 | 3.63% | 7.13% |
| 2 | 23 / 0 | 9.99% | 6.39% |

Each percentage compares the fields immediately before and after a remap on their common coarsening. Both AGN settings round to the same percentages. The [constant run](../qumond_seed_1753181/README.md) changed interpolation throughout hydro and followed a different mesh history. The limiter was first applied at step 2. The earlier difference at step 1 cannot be attributed to it. No uniform reduction in mesh sensitivity follows, and this stress test does not measure a rotation curve error in an observed galaxy. The limiter is opt-in via RAR_QUMOND_CHILD_LIMIT=1 for the tested conserved minmod regrid path.
