# A common z=99 position selects different environments

The [paired seed](../lcdm_peak_l13_ic_1772684/README.md) passes the phase
and geometry checks. The position (127,128,128) on the shifted 256³ grid
was chosen using the baryon-only run. It is unsuitable for assuming a
matched pair of collapsing systems. Use it for numerical and fixed-position
controls. A galaxy comparison needs a separate selection and a larger
parent-volume study before committing to a long zoom.

## Density and motion

Grammar 1772693 and 1772716 measured the following initial contrasts at
the target. Gaussian widths are in parent cells. The LCDM total combines
the gas with displaced CDM using periodic CIC on the base grid, with
mass conservation checked. The calculation omits the extra zoom modes.

| Width | Baryon-only gas | LCDM gas | LCDM total |
|---:|---:|---:|---:|
| 1 | 0.00038225 | -0.04294 | -0.04911 |
| 2 | 0.00038190 | -0.03156 | -0.03989 |
| 4 | 0.00038054 | -0.02598 | -0.03500 |

Only one local maximum appears in the smoothed baryon-only parent at each
width. At width one the nearest LCDM total peak lies 3.61 cells away and
ranks 30,906 of 41,287. At widths two and four no LCDM total peak lies
within the six-cell aperture. These ranks do not predict final halo masses.

On the L13 mesh we subtracted the mass-weighted gas bulk velocity within
six parent cells. The mean outward peculiar velocities in the 0–2, 2–4
and 4–6 shells were -0.00410, -0.00878, -0.01400 km/s for the baryon-only
gas and +1.518, +2.725, +3.086 km/s for LCDM. The outer shell has 99.95%
coverage. Neither the Hubble flow nor an evolved rotation curve enters.

Grammar 1772703 checked the raw initial L13 particle displacements.
The first incomplete CIC stencil occurs at 5.48 parent cells. No particles
starting inside four cells leave the marked region. Among 20,855,371
starting at 4–6 cells, 1,991,262 centres and 2,192,893 full stencils
extend outside the mask. This test does not measure later contamination.

## Finite-volume limitation

Grammar 1772722 used a real FFT with Hermitian multiplicities and checked
the variance against the real-space fields. The six signed modes at
k = 2 pi / L carry 99.831% of the unsmoothed baryon-only density variance
and 1.509% of the LCDM gas variance. Their cross-correlation is nearly one.
The full initial gas fields have a cross-correlation of only 0.12745.

An independent sum weighted by the discrete mode counts, k^0.965 and
the squared signed density transfer gives the following expectations
at fixed Gaussian width 25/256 comoving Mpc/h. The grid spacing is fixed.
Only the 25 Mpc/h box has measured fields in this calculation.

| Side (Mpc/h) | Baryon-only fundamental share | Baryon-only share at wavelengths above 25 Mpc/h | LCDM gas share above 25 Mpc/h |
|---:|---:|---:|---:|
| 25 | 99.76% | 0 | 0 |
| 50 | 85.44% | 99.71% | 2.98% |
| 100 | 39.23% | 99.27% | 3.79% |
| 200 | 32.53% | 99.82% | 3.88% |

The larger lattices still show substantial box sensitivity. No converged
box size follows from these four cases. The suppression pertains to the
adopted GR baryon-only transfer before QUMOND evolution. It cannot establish
a failure of QUMOND gravity or of relativistic MOND cosmologies.

Each subdirectory contains the run summary, revision and manifests from
/gpfs/kjhan/RAR_QUMOND/analysis. The four jobs wrote no snapshots.
