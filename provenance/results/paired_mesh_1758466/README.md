# A spatial resolution check on the paired z = 49 gas perturbations

**Keep the cold ΛCDM evolution out of production.** Its thermal energy
decreases with mesh refinement but still exceeds a bound for resolved
smooth compression. The QUMOND minus Newtonian gas signal has a much
smaller full-band change. The shortest wavelengths remain sensitive
to discretization.

## Matched measurements

Grammar 1758414 at fc34bcbd built the fixed 32³/64³ hierarchy and its
[initial fields](../../tools/paired_mesh_ic.py). The intermediate
32³ GRAFIC fields match the earlier files byte for byte, excluding the
intentionally changed refinement map. The central refined cube still
spans one quarter of each side. The [restriction](build/restriction.patch)
adds 64 finest-cell volume units into each 16³ analysis cell.
The 1,418 signed initial modes on the two hierarchies differ by at most
1.61 × 10⁻⁸ in relative vector norm. The same 25 Mpc/h parent, velocity
normalization, species and phases enter as in the
[16³/32³ test](../paired_sonic_1758319/README.md). Refining the ΛCDM run
also changes the particle sampling and the force resolution.

Array 1758435 at f203c71c completed all six [cases](simulation/cases.txt)
with 36,352 leaves. The ΛCDM trials have 36,352 live CDM particles.
No snapshots or backups were written. Job 1758466 at ecc93d86 ran
[33 tests](analysis/tests.log) and analyzed both hierarchies with
the [same estimator](../../tools/paired_mesh_audit.py). The run checks
include leaf addresses, solver paths and residuals, clocks, gas and CDM
inventories, nonpositive states and flux budgets. The maximum relative
transport energy imbalance across all steps is below 2.1 × 10⁻¹⁴.

| Model at z = 47 | Gas contrast growth, 16/32 | Growth, 32/64 | Relative shift of growth vector | U/U₀, 16/32 | U/U₀, 32/64 |
|---|---:|---:|---:|---:|---:|
| ΛCDM | 3.7744% | 4.5022% | 21.61% | 3.5538 | 2.3778 |
| Newtonian gas | 4.1459% | 4.1289% | 4.49% | 1.00000015 | 1.00000004 |
| QUMOND | 10.1408% | 10.1418% | 3.38% | 1.00000142 | 1.00000036 |

The table uses slope type 9 and the original time steps. Growth compares
the RMS gas density contrast with each branch's own seed. The vector
comparison differences the complex increments from those seeds and
divides their distance by the finer increment norm. Halving the time step
on the finer ΛCDM grid shifts the vector by only 0.00241%. The limiter
acts on 99.978% of its reconstruction sites and none in the two gas-only
runs. Equal redshift corresponds to different elapsed times across the
backgrounds. The baryon-only GR seed remains a conditional choice.

## Thermal test

Use code-unit internal energy density u, K = u / ρ^(5/3) and U = ∫u dV.
If the resolved monatomic gas only advects its initial K and compresses
adiabatically without shocks or mixing, then

    U ≤ max(K₀) ∫ρ^(5/3) dV ≤ max(K₀) Mgas max(ρ)^(2/3).

The second inequality applies to the available per-step extrema.
Interpolate U and the bound separately between the same bracketing
steps. At z = 47 on the finer grid, ΛCDM gives U/U₀ = 2.3778 and a
compression ceiling of 1.2764. At the last stored step, slightly later,
the leaf records permit the first inequality directly. U exceeds that
bound by a factor of 2.233, down from 3.428 on the coarser grid.
The change in mass-weighted mean ln K falls from 1.171 to 0.819.
An excess can include shock heating or unresolved velocity mixing.
This comparison does not attribute the entire excess to numerical error.

The standard minmod controls stop near z = 48. At that redshift the
finer control gives U/U₀ = 1.165, compared with 1.655 using the sound
speed limiter and 1.684 using constant reconstruction at the shorter
time step. The minmod minimum T/μ in that bracket rises from 1.92 to
17.25 K under refinement. The shorter control cannot certify positivity
to z = 47. A smooth-flow reference and a less diffusive flux comparison
are appropriate before changing any defaults.

## Spatial range of the gravity diagnostic

For the same baryon-only seeds, the QUMOND minus Newtonian contrast
vector at z = 47 changes by 2.96% of the finer norm for 0 < |j| ≤ 7.
The corresponding shifts are 1.55%, 18.96% and 40.88% in (0,3], (3,5]
and (5,7]. The near equality of the full-band QUMOND growth values
does not establish small-scale convergence. These two grids alone
cannot determine a convergence order, validate a cosmological MOND
model or discriminate gravity from observed galaxies.

[Growth and thermal limits](analysis/growth.csv) ·
[Complex-vector comparisons](analysis/vectors.csv) ·
[Full audit](analysis/audit.json) · [Archive checksums](archive.sha256)

Original files reside in `/gpfs/kjhan/RAR_QUMOND` under
`builds/paired_mesh_1758414`, `runs/paired_mesh_from_1758414`
and `analysis/mesh_audit_1758466`. Raw manifests refer to uncompressed files.
