# First paired density growth from z = 49 to 48

In the [restricted initial conditions](../qumond_parent_spectra_1757442/README.md)
the gas contrast grows by 3.4815% under QUMOND and by 2.0947% in ΛCDM
over this redshift interval. In the first 1.5 Myr after initialization
the ordering reverses. The effective expansion histories give the
ΛCDM and baryon-only runs different durations between the same redshifts.
All values below describe one small box. The unmodified high-Mach
ΛCDM gas integration becomes thermally unreliable near the endpoint.
These are numerical diagnostics. Longer growth or galaxy predictions
require a stable energy treatment and spatial convergence.

## Separate two comparisons

All three branches start at a = 0.02 to GRAFIC precision. ΛCDM contains
live CDM and its own baryon field. The Newtonian gas control and QUMOND
use identical baryon-only GR transfers with a Λ background and no CDM.
Both backgrounds share primordial normalization and phases. Density,
velocity, discretization and expansion differ across cosmologies.
No star formation, feedback, cooling, enrichment, dust or radiation is
active in this test.

The table uses the shorter time steps and **gas contrast in every
column**. In particular the last column has a different denominator from
the [initial acceleration ratio](../paired_z49_1757679/README.md).
Growth is the fractional increase of RMS relative to each branch's own seed.

| Endpoint | ΛCDM gas | Newtonian gas only | QUMOND | QUMOND RMS / ΛCDM gas RMS |
|---|---:|---:|---:|---:|
| Initial | 0 | 0 | 0 | 0.65513% |
| z = 48.75 | 0.5162% | 0.4998% | 0.5885% | 0.65560% |
| z = 48.50 | 1.0374% | 1.0048% | 1.3621% | 0.65724% |
| z = 48.00 | 2.0947% | 2.0306% | 3.4815% | 0.66403% |
| 0.50 Myr | 0.7008% | 0.2686% | 0.2943% | 0.65249% |
| 1.00 Myr | 1.3988% | 0.5371% | 0.6395% | 0.65023% |
| 1.50 Myr | 2.0940% | 0.8056% | 1.0355% | 0.64834% |

At z = 48 the elapsed times are 1.50054 and 3.79263 Myr.
At 1.5 Myr the corresponding redshifts are 48.00035 and 48.59844.
The [runtime times](growth_clock_1757907/clocks.json) agree with
independent FRW integration within 0.001 Myr. The elapsed-time comparison
is a subsequent diagnostic. The redshifts were fixed before running.
An equal elapsed time since z = 49 does not imply a common age since the
Big Bang.

## Spatial and temporal sensitivity

[The diagnostic](../../tools/paired_growth.patch) restricts leaf gas
density to the same 16³ mesh by volume, checking exact Cartesian
coverage. Every initial cell agrees with the original GRAFIC fields.
Form δ = ρ / mean(ρ) − 1 per epoch. Interpolate δ between bracketing
records before taking the Fourier norm. Use the 1,418 signed modes
with 0 < |j| ≤ 7 in a periodic 25 Mpc/h box. Both signs count in
Parseval's sum. No window deconvolution is applied.

- At z = 48, halving the time step changes the QUMOND minus Newtonian
  gas contrast vector by 0.0253% of its norm. Replacing minmod by
  piecewise constant reconstruction changes that vector by 7.99%.
  This is a scheme comparison, not a mesh convergence estimate.
- On the shorter steps, 95.54% of the squared difference lies along
  the initial gas field. This fraction uses the squared real projection
  of the difference onto the seed divided by the total squared difference.
  The full-band signal is dominated by the longest wavelengths.
- In 5 < |j| ≤ 7 the QUMOND RMS reaches 2.099 times its tiny initial
  value. Only 0.065% of the squared QUMOND minus Newtonian difference
  in this band lies along its seed. Changing reconstruction moves
  that difference vector by 73.2%. A physical small-scale enhancement
  cannot be established at this resolution.

[Redshift table](growth_audit_1757873/growth.csv) ·
[Elapsed-time comparison](growth_clock_1757907/comparison.csv) ·
[Checks and exclusions](growth_audit_1757873/audit.json).

## Thermal failure and retained data

All three Slurm simulation batches ended with a failure. The
[review](../../tools/paired_growth.py) accepts nine clean cases individually.
It requires positive thermal energy on every stored epoch, passing solver
checks, correct gas and particle inventories, complete records and no dumps.
The [26 tests](growth_audit_1757873/tests.log) passed. No temperature floor
or dual-energy switch was added. The gas mass drift in every retained
sequence is below 4 × 10⁻¹⁶ on the restricted grid.

| Grammar job | Disposition |
|---|---|
| [1757725](1757725/status.txt) | Build at 6dd3c97d. A negative thermal energy at step 15 rejected ΛCDM. The launcher lost the remaining cases through standard input. |
| [1757779](1757779/status.txt) | Launcher fixed. Four gas-only trajectories passed. Native ΛCDM went negative on updates 29 and 58 with expansion limits 0.00075 and 0.000375. Both extended runs are excluded. |
| [1757835](1757835/status.txt) | Two native ΛCDM reruns through steps 28 and 56 bracket all target redshifts. The density and thermal records agree byte for byte with the corresponding prefixes. Three constant reconstruction cases passed. The alternate multidimensional limiter failed on update 47. |
| [1757873](growth_audit_1757873/COMPLETE) | Inputs, per-step inventories, solver residuals, clocks, spectra and redshift interpolation checked. |
| [1757907](growth_clock_1757907/COMPLETE) | Reproduced the redshift results before comparing equal elapsed times. |

Minimum T/μ in the two records bracketing z = 48 reaches only 1.93 K
in the short-step native ΛCDM branch, from 33.9 K initially. Even the
positive endpoints should be treated with caution. The zero-slope
control preserves positivity for 60 steps while changing the gas growth.
The next calculation should locate the loss in the cellwise transport
and gravity energy budget before any long hydro run.

Diagnostic binaries remain on Grammar in
`/gpfs/kjhan/RAR_QUMOND/runs/paired_growth_from_{1757679,1757725,1757779}`.
The archive includes effective inputs, original checksums, compressed
logs and the extracted tables. No snapshots or backups were written.
