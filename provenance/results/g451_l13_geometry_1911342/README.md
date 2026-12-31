# G451 level-13 initial-condition geometry

Grammar job 1911342 checked the same G451 Lagrangian selection in both cosmologies at $z=99$. Both configurations enclose all 2,015 traced parent cells with the same comoving padding used at level 12. The native lagMUSIC checks give identical Poisson and convolution hierarchies for the two models. The finest Poisson rectangle has dimensions $1034\times708\times852$. The largest FFT has dimensions $2088^3$. One real double-precision array of that size occupies 67.82 GiB before the other generator allocations.

The level-13 Fourier corner is 1,783.04 $h\,\mathrm{Mpc}^{-1}$. The tables used by the running level-12 zooms end at 1,525.20 in ΛCDM and 951.20 in QUMOND. The checked configurations use the existing extended tables with endpoints of 1,900.51 and 1,902.81 in the same units. The new setups use the same level-8 translation and existing level-8 through level-12 seed values. The FFT extents at levels 11 and 12 change. A resolution comparison requires shared phases in the actual generated fields and a check of overlap across the two hierarchies.

## Particle mass budget

The conversion uses the archived [parent counts within the overdensity radius](../zoom_apertures_1804240/) and [parent counts at observed radii](../zoom_disc_radii_1804345/) for five G451 centres at $z=0$. At level 12 one collisionless parent particle supplies the CDM mass of 4,096 zoom particles at the cosmic CDM fraction. Level 13 gives eight times as many equivalents at a fixed enclosed CDM mass.

| Aperture | L12 CDM mass equivalents | L13 CDM mass equivalents |
|---|---:|---:|
| $R_{200\rm c}$ | 5,431,296–5,492,736 | 43,450,368–43,941,888 |
| $0.1R_{200\rm c}$ | 233,472–290,816 | 1,867,776–2,326,528 |
| 20.87 proper kpc | 815,104–835,584 | 6,520,832–6,684,672 |

The 20.87 proper kpc aperture is the outer NGC 2403 measurement used for planning the target. The parent mass conversion gives a planning estimate for ΛCDM. The actual disc requires particle counts, contamination checks and a radial force convergence test in the evolved zoom. In QUMOND the sampling measurements use stellar particles, gas-cell masses and the native force on the disc scales.

The successful job took four seconds with a peak rank RSS of 102.61 MiB. The preceding attempt, 1911337, measured the same geometry and failed while writing the provenance manifest. The verified [Slurm records](slurm.psv), [geometry](geometry.json), and [transfer ranges](inputs.json) are archived here. The manifest checks apply to the original job directory on Grammar. Both jobs ran a geometry-only executable and produced configuration files, logs and small geometry tables.
