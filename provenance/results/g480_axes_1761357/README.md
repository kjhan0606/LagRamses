# Group 480 force-gradient orientations on common mass labels

Grammar job 1761357 uses revision 48c76264 and the first eleven force records from L11 job 1759522 and ongoing L12 job 1759575. These are interim data. The two executable files and label selections agree byte for byte. The analysis verifies the force hashes before and after reading, tests a 12 degree rotation, eigenvalue order reversal and exact degeneracy, and checks the eigenvalue perturbation bound.

At matched clock times (within 32 double precision epsilons in relative scale factor), compare the extreme eigenvectors of the symmetric trace-free part of the force gradient on the initial Lagrangian lattice. Each L9 octet contributes one acute angle per axis, independent of the sign assigned to the eigenvector. The minimum eigenvalue describes relative compression and the maximum relative extension. The axes do not measure present-day spin or the Eulerian potential of a disk.

[The table](axes.csv) includes all octets, a resolved subset at each epoch and a fixed subset passing at every matched epoch. For each extreme axis, both gaps to the middle eigenvalue must exceed twice the spectral norm of the paired tensor difference. This conservative selection uses the measurements from both resolutions and favors agreement. It diagnoses sensitivity to near degeneracy and cannot establish convergence. The two regional masks overlap and octets are spatially correlated. Counts are descriptive.

## Measurements

All eleven epochs matched. Median and 90th percentile angles below are in degrees and include all octets. The final column gives the fixed subset size and its step 10 median.

| Region | Axis | Step 0 | Step 10 | Above 30 degrees at step 10 | Fixed count and median |
|---|---|---|---|---|---|
| Virial intersection | minimum | 2.16 / 8.27 | 2.18 / 8.12 | 104 of 9360 | 7816 / 1.90 |
| Virial intersection | maximum | 1.92 / 5.94 | 1.85 / 5.75 | 43 of 9360 | 8310 / 1.68 |
| Inner union | minimum | 2.62 / 11.41 | 2.78 / 9.82 | 6 of 384 | 300 / 2.28 |
| Inner union | maximum | 2.19 / 6.53 | 2.02 / 6.33 | 5 of 384 | 326 / 1.81 |

Inner minimum-axis medians range from 2.565 to 2.780 degrees over the eleven records. The small typical angles coexist with [early shear amplitude differences](../g480_drift_1760668/README.md). The six large inner minimum-axis offsets at step 10 fail the separation criterion. This is partly inherent in the criterion and does not identify the cause of those offsets. No bound on late halo orientation or rotation-curve error follows from this test.

Verify the retained files with `sha256sum -c artifacts.sha256`.
