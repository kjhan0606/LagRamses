# The first nonpositive thermal energy occurs during gas transport

Grammar 1757995 at fdc0cc65 traced the [failed ΛCDM extension](../paired_growth_1757873/README.md)
at a fractional expansion cap of 0.00075. The diagnostic job completed
because it reproduced and localized the known failure. The minmod
simulation itself aborted with exit 128. The control completed normally.
There are no snapshots or backups.

## Where the energy changes

For each of the 4,032 coarse leaf cells calculate E − |p|²/(2ρ)
in code units from total energy density E, momentum density p and
density ρ. The five measurements are at entry, after initialization of
the transport buffer, after hydrodynamic fluxes and reverse exchange,
after the gravity update in set_uold and after synchronization.
The minimum first crosses zero in cell (2, 3, 6), using zero-based
Cartesian indices on the 16³ mesh. It lies away from the refined
patch at indices 6 through 9 along each axis. The [diagnostic patch](../../tools/paired_thermal.patch)
leaves the existing positivity checks in place.

| Same cell on update 29 | Minmod | Piecewise constant |
|---|---:|---:|
| Before transport | 8.27476 × 10⁻¹⁴ | 4.41207 × 10⁻¹² |
| After transport | −4.58397 × 10⁻¹⁴ | 4.44386 × 10⁻¹² |
| After first gravity term | −4.58397 × 10⁻¹⁴ | 4.44386 × 10⁻¹² |
| After final synchronization | −4.58397 × 10⁻¹⁴ | 4.44386 × 10⁻¹² |

At a = 0.02043991 (z = 47.9239) only one coarse leaf is negative.
Transport reduced this cell's thermal energy on each of the 29 updates.
Over the interval the sum of those changes is −3.62889 × 10⁻¹², compared
with an initial 3.58305 × 10⁻¹². Across both runs the largest absolute
thermal change in any tracked gravity-only interval is below 3.31 × 10⁻²³.
The two calculations have identical initial conserved energy records
and initial force tables. The minmod gas history through the last
positive start matches the failed parent byte for byte.

## Scope

The check localizes the first sign change to transport. It does not
separate the predictor, gravity entering the predictor, reconstruction
and face fluxes. A cell's internal energy can change during transport
even when the conserved fluxes balance globally. Pressure correction,
radiative cooling and feedback were off. This is a high-Mach numerical
limitation of the native ΛCDM integration. It cannot provide evidence
for a physical difference between gravity laws.

The zero-slope control increases thermal energy in this cell at every
update. Its altered density growth precludes treating that outcome as
a converged cure. Before long integrations, evaluate a conservative
positivity-preserving flux correction with symmetric face updates,
and check both thermal and density accuracy against an independent
reference at higher resolution. Keep failures visible in the comparison.

[Cell history](cell.csv) · [Thermal budget](budget.json) · [Exit status](status.txt) ·
[Replay](job.sbatch) · [Measurement checks](../../tools/paired_thermal.py).
The full diagnostic records remain in
`/gpfs/kjhan/RAR_QUMOND/runs/lcdm_thermal_from_1757779`.
The raw hashes refer to uncompressed files.
