# Gas density response at three resolutions

A fixed primordial realization supplies 1,418 signed Fourier modes at redshift 49. We change the baryon transfer calculation at fixed primordial phases. Each Newtonian gas and QUMOND pair shares the initial density, velocity and expansion history. The initial conditions do not follow from a relativistic MOND perturbation theory. The separate LCDM control contains live dark matter and follows a different expansion history.

The fixed meshes have 16, 32 and 64 cells per side at the base level. One finer level covers the central quarter of each side. The adiabatic gas test excludes cooling, heating, star formation, feedback, dust and radiation transport. The periodic composite solve uses a tolerance of 1e-9. At each resolution the gas pair takes 68 synchronous steps. The slope bound based on the sound speed remains inactive in the gas-only pairs. No simulation snapshots or backups were produced.

## Gas results at redshift 47

The dense transfer input on the finest mesh gives rms density growth of 4.121 per cent for Newtonian gas and 10.170 per cent for QUMOND. D denotes the QUMOND density contrast minus the Newtonian gas contrast in complex Fourier space. All meshes use the same volume average to 16³ cells before measuring modes. Each column gives the norm of a change in D divided by the norm of D for the denser transfer calculation at the indicated resolution. The transfer comparison uses the original transfer calculation on the same grid. The mesh comparison halves the base spacing at fixed dense input.

| Mode length | Transfer, 32 | Grid, 16 to 32 | Transfer, 64 | Grid, 32 to 64 |
|---|---:|---:|---:|---:|
| (0,3] | 2.63% | 1.57% | 2.64% | 0.25% |
| (3,5] | 9.58% | 18.96% | 9.14% | 4.20% |
| (5,7] | 7.91% | 40.92% | 7.82% | 10.64% |
| (0,7] | 2.77% | 2.99% | 2.77% | 0.68% |

On the two finer grids the integrated change under refinement falls below the transfer sensitivity. The shortest retained wavelengths remain sensitive to resolution. Neither the transfer error nor the continuum solution is known. No rotation curve is measured here. The LCDM control also remains thermally sensitive. At redshift 47 the integrated internal energy in code units on the 64 base mesh has risen by a factor of 1.637 while smooth compression permits at most 1.286. Comparing directly with the gas pair would mix the force law, thermal histories, initial conditions and elapsed times.

## Provenance and checks

Grammar 1759177 prepared the fields and 1759182 tasks 0 through 5 evolved the dense pairs. The stage directory preserves jobs, code, launch configurations, logs and file digests. The earlier [two-grid analysis](../dense_audit_1759197/) remains available separately. The new audit uses all three grids, including the matched LCDM mass replay from 1759331.

Grammar 1759401 at 2ba36459 passed 39 software tests and checked the histories, clocks, force residuals, mass budgets and thermal evolution. See [growth.csv](analysis/growth.csv), [responses.csv](analysis/responses.csv) and [audit.json](analysis/audit.json). In growth.csv the base column gives the logarithm of the base cell count per side to base two. In responses.csv the same label gives the cell count itself. The term change_seed denotes transfer replacement at the same primordial phases.

Grammar 1759848 at 7751be61 independently reconstructed all 60 growth rows and 112 response distances from saved density records bracketing four epochs. To verify the archive run `sha256sum -c local.sha256` from the root. To replay the density measurements run `python3 dense_brackets.py` in brackets with NumPy on a compute node. The script transforms each record using a real FFT and interpolates normalized coefficients. The thermal and force checks require raw files. The original input manifests reference /gpfs/kjhan/RAR_QUMOND. The local checksums cover the files packaged here.
