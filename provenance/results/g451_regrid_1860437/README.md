# Reusing the QUMOND potential after a mesh change in Group 451

We compared four gas updates from the same checkpoint at redshift
58.8322. Both runs started at step 480, used 16 CPU ranks in the
same Grammar allocation and advanced the gas through update 483.
The reference ran first. The [reference namelist](reference/effective.nml)
and [trial namelist](remap/effective.nml) agree byte for byte. Each update
advanced supercomoving time by 0.0425. The gas contained no stars
or sinks. The [reference run](reference/overlap.json) and the
[trial run](remap/overlap.json) reproduced the gas and tracer masses
in the first update after the parent checkpoint.

## Time and iteration counts

| Quantity | Production solver | Remapped initial guesses |
| --- | ---: | ---: |
| Wall time including launch and restart (s) | 1978.763 | 1505.487 |
| First coarse update (s) | 634.13 | 562.50 |
| Next three coarse updates (s) | 435.67, 435.14, 437.36 | 300.71, 304.43, 302.04 |
| Total iterations over both Poisson equations | 336 | 217 |
| Largest relative residual | 9.93 × 10⁻¹⁰ | 9.93 × 10⁻¹⁰ |
| Largest fractional imbalance in phantom density | 1.13 × 10⁻¹⁴ | 1.03 × 10⁻¹⁴ |

The [trial](remap/runtime.txt) maps the two potentials to the new
mesh before starting each Poisson solve. The solver also maps the
last increments in the potentials. An update of the stellar sources
can preserve the increments only if all ranks report identical gas
densities at the same time and no particles or sinks. Four mesh
changes supplied three subsequent predictions in the trial. Both
solves used the original residual tolerance of 10⁻⁹.

The total iteration count fell by 35.4 per cent. Wall time fell by
23.9 per cent in a single sequential comparison on a shared node.
The measurement includes initialization and the first solve. The
[earlier stellar test](../zoom_gas_predictor_1805016/) discarded the
increments after stars appeared and showed no savings. We do not
apply the measured reduction to the queued production estimates.

## Acceleration and gas

The [comparison](comparison.json) checks the same steps, times,
leaf counts, mesh changes and sample coordinates. We sampled
4,096 locations per field evaluation across 16 ranks. The 13
evaluations give 53,248 paired records. Of the records, 5,322
lie in the [2,015 initial cells](../g451_region_history_1860287/).
The sample uses a fixed stride on each rank. Locations can repeat
across evaluations. Evaluations with equal step, source generation
and time share one error estimate.

For each group we divide the rms vector difference in acceleration
by the rms reference acceleration over the same sample. The largest
ratio is 4.12 × 10⁻¹⁰ in the box and 7.43 × 10⁻¹⁰ in the initial
cells. The largest individual difference divided by the corresponding
rms is 6.22 × 10⁻⁹ in the box and 4.56 × 10⁻⁹ in the initial cells.
The global gas masses agree at the precision of the logs. The largest
relative differences in total gas energy and tagged mass are
5.36 × 10⁻¹⁴ and 4.45 × 10⁻¹⁶ or less. Agreement between initial
guesses cannot establish absolute force accuracy at AMR boundaries
or convergence during galaxy formation.

## Inputs and storage

Grammar job 1860437 used the [staging script](../../tools/g451_regrid_stage.sh),
[batch file](job.sbatch) and [comparison code](../../tools/g451_regrid.py)
at revision 8b8c70c0f81ccb96399831f637923b6e839882d6. The reference
binary came from build 1793072 at 057190887c8c7136747de8c7921b309fee187268.
The trial used build 1804913. The [build script](../../tools/peak_delta_build.sbatch)
linked only the composite runtime from e4532378abb3bf406c91f917555967034d1e86bf
against the objects from build 1793431 at 3cfd1e72e0a5907ffe0b6806a4246bc701f9009c.
Only the composite runtime source differs between the two linked
solver versions. The [input hashes](staged.sha256) identify both
executables. The [output policy](policy.txt) records the input link,
working allowance and each output clock. Both runs linked to the
original 10,852,315,008-byte checkpoint. Neither run wrote a
snapshot or a backup. The per-rank logs and their checksums remain
under /gpfs/kjhan/RAR_QUMOND/runs/g451_regrid_ElCtgaDb.
