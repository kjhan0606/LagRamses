# NGC 1744 changes with the mesh and period

Grammar 1751504 completed on grammar068 in 389 s using one CPU.
The step reached 14,852,572 KiB RSS. The [runner](../../tools/ngc1744_centre_grids.sbatch)
verified the [nominal calculation](../ngc1744_centres_1751479/README.md)
at revision 5c50e340811cc9a6f196c3ab52d4a3608aebf4fe and kept the
packed source maps, gas tracer, heights, and halo assignments fixed.
The fine grid halves the cell width at fixed period. The wide grid
doubles the period at fixed cell width.

The [beam table](products/beam_changes.csv) records QUMOND minus NFW
for the contrast of opposite sector velocity sums. The table below
gives the range across four centre cases for resolved stars after
smoothing. Each model pair uses the same mass map. All values are in
km s⁻¹ except the middle radius in kpc.

| Middle radius | 256³, 64 kpc | 512³, 64 kpc | 512³, 128 kpc |
| ---: | ---: | ---: | ---: |
| 6.13 | −0.577 to −0.520 | −0.631 to −0.593 | −0.586 to −0.535 |
| 6.85 | +0.910 to +1.784 | +1.090 to +2.045 | +0.855 to +1.718 |
| 7.57 | −0.661 to −0.493 | −0.723 to −0.545 | −0.648 to −0.483 |

The three contrasts retain the same respective signs across the 12
combinations. No triplet passes the [0.05 dex matching test](products/ray_matching.csv)
for every case. For resolved stars in the raw field the smallest
worst mismatch among fully positive triplets is 0.244 dex.
None of the triplets with resolved stars retains positive inward
baryon forces on every ray after subtracting the force at the origin.
A stable sign alone cannot establish discrimination at fixed baryonic
acceleration. The grid comparison samples nominal photometry only.

The full manifest passed. Run `sha256sum -c --ignore-missing artifacts.sha256`
here to verify the archived tables and field reports. The original
mass maps and force arrays remain in the run directory.
