# Can any G451 halo contain a million high-resolution CDM particles at redshift 58.832?

**No.** At this epoch at most 156,269 particles of the finest mass can lie within any sphere whose mean density reaches 200 times the critical density in the ΛCDM box. This is an upper bound. The calculation assigns no centre or radius to a galaxy.

[Job 1898796](slurm.psv) read the two [production snapshots](snapshots.txt) at the same expansion factor, 0.01671340773. The [particle inventory](resolution.json) found 51,043,042 CDM particles, including 32,763,848 with mass 24,775 solar masses in the snapshot units. The mass at every ID agreed with the [independent reference](particles.json). The ΛCDM mesh contained 52,667,756 gas cells and QUMOND contained 48,499,508. Neither snapshot contains stars or black holes. The QUMOND box has no CDM particles. We do not apply the CDM count criterion to that model.

## A bound independent of the choice of centre

The [analysis](../../tools/g451_resolution.py) sums the gas mass of every AMR leaf into its level-eight ancestor. The leaves fill each ancestor exactly once by volume. We add particles at their positions, keep a count of the finest CDM particles and compute periodic sums over contiguous blocks of three cells along each axis. The total ΛCDM mass is 1.000000000000009 in code units.

Let \(w\) denote the cell width as a fraction of the box. If \(r\le w\), the sphere of radius \(r\) is contained in the block around the cell that contains its centre, including across a periodic boundary. Every mass is nonnegative. The mass and particle count of that block therefore bound both quantities in the sphere. At the finest width used for this test, \(1/256\) of the box or 2.4186 proper kpc, the largest count in any block was 156,269.

We double the width at each subsequent level by summing groups of eight cells. A sphere with \(w/2<r\le w\) must contain at least

\[
 {4\pi\over 3}(w/2)^3\,200\,{\Omega_m+\Omega_k a+\Omega_\Lambda a^3\over\Omega_m}
\]

in box mass units to reach the required mean density. This follows from the Friedmann expansion of the simulated ΛCDM background and the [density unit](../../../patch/cuRamses/units.f90). For the interval from 2.4186 to 4.8372 kpc the threshold was \(4.9935\times10^{-5}\). Even the most massive block held only \(2.1071\times10^{-5}\). Every larger [radius interval](resolution.json) failed the same necessary condition. Beyond 65.68 kpc even the total mass of the periodic box is insufficient. The comparison allows a relative margin of \(10^{-6}\) on the mass sums. Failure to exclude a halo at a later time will require a direct measurement of its radius, particle count and contamination.

## Gas at common positions

For each [hydrogen density maximum](report.json) within the traced region we used that position in both models. The table shows gas mass in millions of solar masses within 4 proper kpc. The estimate counts cells by their centres. The lower bound counts whole cells inside the sphere. The upper bound includes the full mass of every intersecting cell. These intervals cover the geometric ambiguity at the aperture boundary only.

| Position used for both models | ΛCDM estimate [bounds] | QUMOND estimate [bounds] | Finest CDM count in ΛCDM | Coarser CDM count in ΛCDM |
| --- | ---: | ---: | ---: | ---: |
| ΛCDM peak | 477.8 [440.1, 515.7] | 356.1 [326.2, 386.4] | 112,452 | 0 |
| QUMOND peak | 360.5 [329.8, 391.9] | 355.4 [319.8, 399.2] | 79,681 | 0 |

The bounds separate at the ΛCDM peak and overlap at the QUMOND peak. At 8 kpc around the QUMOND peak, coarser particles contribute 11.37 per cent of the CDM mass in ΛCDM. Neither centre identifies a stellar system. The peaks were selected in these same snapshots, and the two runs have [different initial perturbations](../g451_trace_ic_models_1802002/). These measurements cannot establish a change caused by the force law alone or yield a galaxy rotation curve.

## Reproduction and follow-up

The [five tests](tests.log) include exact periodic edges, a compact object split across three faces, direct counts in randomly sampled spheres, partial gas cells and black hole mass accounting. [Jobs 1898803 and 1898804](followup.psv) use the same code after the paired measurements near redshift 49 and at redshift 39. They reselect both gas peaks at each epoch. The apertures measure the environment at that time and cannot trace a fixed parcel of gas.

Run `sha256sum --strict -c grammar.sha256 followup.sha256` here to verify the compact records. The snapshot checksums refer to the original files on Grammar.
