# First gas step at z = 49 on a fixed two-level mesh

Grammar 1757679 at 731ed125 completed in 50 seconds. The two new gas-only
runs used the [same initial gas](../qumond_parent_spectra_1757442/README.md)
and time step. The two native ΛCDM controls are the verified runs from
1757586 with their original executable built in 1757472. No snapshots or
backups were written. The full raw tables remain in
`/gpfs/kjhan/RAR_QUMOND/runs/paired_z49_center_from_1757586`.

## Initial proper peculiar acceleration

[Volume-weighted results](summary.json) at a = 0.02 in a 25 Mpc/h box,
over 4,544 leaf cells at levels 4 and 5. The base leaves occupy 98.44%
of the volume. The gas-only source uses baryon-only GR transfers and
a Λ background. The initial phases and primordial normalization are
shared between cosmologies. Their density and velocity transfers differ.

| Gravity and matter | RMS (m/s²) |
|---|---:|
| Newtonian gas plus CDM | 2.84292 × 10⁻¹¹ |
| Newtonian gas alone | 4.96283 × 10⁻¹⁴ |
| QUMOND gas alone | 2.40879 × 10⁻¹² |

QUMOND raises the RMS by a factor of 48.54 over Newtonian gravity on
the same gas. The result reaches 8.473% of the native ΛCDM RMS with a
vector cosine of 0.7203. The ratio is 8.46% on the base leaves, 9.71%
in the fine boundary region and 15.91% on the 64 fine interior cells.
Those regions sample different volumes. They do not measure convergence.

The [Fourier calculation](../paired_seed_1757515/README.md) gives
8.265% and an upper bound of 8.414% using its own continuum inputs,
projection and ΛCDM normalization. The native solve changes the source
assignment, gradients and denominator. The native ratio cannot be tested
against that numerical bound. [Volume and seed tests](../seed_volume_1757552/README.md)
show sensitivity to missing long waves and the transfer choice. These
initial accelerations do not predict the present-day RAR.

## First gas response

The two gas-only runs span an estimated 0.116489 Myr. Their final
peculiar velocities differ by 0.008632 km/s RMS. The contributions
from the two gravity kicks are 0.004312 and 0.004319 km/s RMS, and
the pre-kick difference is 1.30 × 10⁻⁹ km/s. The signed cross terms
are retained in the summary. The native ΛCDM step spans 0.110095 Myr.
Only the initial fields are compared across cosmologies. This short
adiabatic calculation leaves cooling, star formation, enrichment and
feedback inactive. It cannot measure the growth of an evolved galaxy.

## Numerical checks

- The original long ΛCDM step in 1757559 triggered negative internal
  energy diagnostics. Expansion caps 0.0015 and 0.00075 in 1757586
  removed them and gave identical initial force tables. The 512 repeat
  visits after particle-list merging correspond to the fine particle
  count. The inventory requires 4,544 unique CDM particles and the
  expected deposited mass. The grid Poisson relative residual is
  2.66 × 10⁻¹⁵ on the base and 1.03 × 10⁻⁴ on the 64 fine interior cells.
- [Grammar 1757668](zero_1757668/offsets.txt) at d78772ca replayed
  the gas endpoint rejected in 1757586. Projecting the residual
  constant after background subtraction reduces the relative mean
  from 1.012 × 10⁻¹² to 4.08 × 10⁻¹⁸. The maximum difference from
  the quadruple-precision reference divided by the source norm is
  4.57 × 10⁻¹⁶. The direct solver still rejects an incompatible source.
- The isolated rebuild kept the existing inventory patch. The fixed-epoch
  tests and 23 Python tests passed. Absolute fractional gas mass changes
  were at most 3.11 × 10⁻¹⁵. Force accuracy near AMR interfaces and
  convergence over multiple steps still require independent checks.

[Launch](job.sbatch) · [Effective paths](paths.txt) · [Build and test hashes](inputs.sha256) ·
[Raw hashes](raw.sha256) · [LCDM audit](zero_1757668/records.json).
The logs in this archive use gzip. The original hashes refer to their
uncompressed contents.
