# A fixed density wave on uniform and locally refined meshes

Grammar 1781972 ran two four-step diagnostics from 10b4bc73, built
against the verified objects from 1781639. Grammar 1781991 measured
the forces with 90a42853. The executable replaces the deposited source
after rho_fine in an isolated build. It supplies the cell mean of the
same periodic density contrast on every Poisson level. Gas and particle
motions do not change that contrast. These runs cannot test energy
conservation or a physical growth rate.

The input wave comes from the L3 GRAFIC baryon contrast in 1781801.
Four complex coefficients reproduce the input to an RMS difference of
1.54e-9, compared with an input RMS of 0.0872. The test checks that
restricting the exact cell means reproduces the coarser means.
For Fourier frequency k in cycles per box, we use the centre force
i k delta(k)/(2 pi |k|²) and normalize the measured acceleration by
1.5 Omega_m a. This removes the epoch dependence of the prescribed
source. The solution has zero z component. The verification checks
source values, cell counts, unique positions, volume and common epoch
across levels. Neither run generated a snapshot.

| Step | Uniform grid | Uniform relative L2 | Disc leaves | Disc relative L2 |
|---|---|---:|---:|---:|
| 0 | 8³ | 1.408% | 512 | 1.408% |
| 1 | 16³ | 0.567% | 1,464 | 1.884% |
| 2 | 32³ | 0.156% | 5,979 | 0.622% |

At step 2, the same 62 finest cell centres inside the tilted test
cylinder give 0.601% vector error on the local mesh and 0.156% with
uniform FFT. The entire L5 patch gives 0.709%. The two-cell boundary
layer gives 0.729% and the interior 0.660%. The error extends beyond
the boundary layer. This comparison includes the coarse boundary
conditions and the different solvers used on partial and full levels.

On opening L5 the normalized volume integral of squared force changes
from 1.00515 to 1.00934 times the continuum value. Analytic forces
sampled on those same leaves give 0.99752 and 0.99981. Thus the
0.00418 increase in units of the continuum integral includes 0.00229
from quadrature alone. The remaining change is about 0.00189.

In 1781918 the magnitude of the high-load live epot rose by about 4.5%.
The smooth-source control yields a much smaller change. The displaced
CDM and gas in the live run do not have this exact Fourier source.
Subtracting the two changes would not isolate a particle effect.
Use a replay of the actual deposited source to quantify that difference.
This Newtonian fixture sets no error bound for QUMOND or galaxy RAR.
