# DDO 154 live wave in a three-dimensional fixed disk

Grammar array 1766768 completed three CPU runs, with elapsed times of
13 s, 1 min 53 s and 3 min 15 s. All checksums passed. The runs evolve
the mass-compensated SPARC-halo radial seed with the 0.20 kpc gas
scale height, using the same spherical fixed dark envelope. They
compare the three-dimensional stellar and H I disk with a spherical
baryon source built from the same enclosed-mass profiles. The
spherical mesh densities are normalized to the corresponding
Cartesian disk masses. The fixed sources stay constant over 80 Myr.
The calculation propagates the wave in the reflection-even subspace
of a periodic Cartesian box and solves its self-gravity with the
seven-point Poisson operator. An analytic reflected Fourier mode
verified the Poisson sign and a complex kinetic update verified
norm preservation. The files contain four times of compact
diagnostics and equatorial ring speeds. No snapshots were written.

| Periodic box (kpc) | Full mesh | Cell width (kpc) | Disk speed at 0.294 kpc, 0 → 80 Myr (km/s) | Spherical control, 0 → 80 Myr (km/s) | Disk wave axis ratio at 80 Myr |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 128³ | 0.15625 | 12.513 → 12.436 | 13.425 → 13.586 | 0.96615 |
| 20 | 256³ | 0.078125 | 12.694 → 12.480 | 13.579 → 13.596 | 0.96542 |
| 25 | 320³ | 0.078125 | 12.696 → 12.498 | 13.582 → 13.612 | 0.96549 |

The axis ratio is the square root of the ratio of vertical to
in-plane second moments of the wave density within 1 kpc. The
spherical control gives unity at every sampled time. In the
25 kpc box the disk and spherical speeds already differ by
0.885 km/s at the initial time, when both runs share an identical
wave. After subtracting that initial baseline the differential
speed change at 80 Myr is −0.229 km/s. Doubling resolution at
20 kpc changes the differential evolution by 0.0084 km/s.
Increasing the box size at fixed cell width changes the
differential evolution by 0.0014 km/s. The whole-box mass error
is below 7e-14 in all runs. The final energy differs from the
initial value by less than 8.4e-8 in relative magnitude.

The 25 kpc disk run has a maximum exterior difference of
0.48 km/s from the archived NFW speed across the sampled rings
outside the join and times. The 20 kpc high-resolution case
gives 1.04 km/s for the same maximum. This comparison includes
the effect of the periodic disk force and the finite Cartesian
representation of the spherical wave. The near-centre paired
response is consequently more robust than the absolute outer
rotation curve. The 3D wave starts from the spherical equilibrium
and evolves under a prescribed, axisymmetric baryon distribution.
A fully relaxed 3D wave, isolated-boundary force comparison and
beam-convolved H I spectra are separate validation steps. The
calculation samples one halo and one gas height.
