# Recover the calibrated parent at the first crossing of a = 0.1

Job 1790857 reached the requested output, then failed the energy
check. Its output and FAILED marker are untouched. Its dependent
ΛCDM job 1790858 and the comparisons tied to that pair could not
proceed. Job 1795122 encountered a second discrepancy during the
diagnosis. [1795130](results/peak_z9_log_1795130/precision.json)
checked all 1,448 intervals and deliberately refused to certify
the original run.

* The first failed balance was at step 933, counting from zero.
  The energy residual exceeded 10⁻²¹ on 390 steps. Its largest
  absolute value was 8.85 × 10⁻¹⁹ in code units. Its largest
  ratio to the energy before transport was 3.60 × 10⁻¹⁴.
  The mass and three momentum budgets passed throughout.
* Twelve comparisons of the rank-local minimum internal energy
  failed after the endpoint gravity kick. In all twelve the cell
  ID was unchanged. The largest absolute change was 1.59 × 10⁻²²,
  and the largest fractional change was 2.50 × 10⁻⁸. These maxima
  occurred at different steps.
* The partial flux update can have negative thermal energy before
  the gravity work is included. None of the monitored complete
  updates had nonpositive thermal energy. This alone does not
  establish energy conservation.

[Build 1795115](results/peak_z9_build_1795115/) reproduced the old
executable by relinking the original objects. It then summed
the conserved variables and work in binary128 alongside the
binary64 sums. [Two steps](results/peak_z9_gate_1795132/) reproduced
the initial reference checks. The maximum absolute energy residual
fell from 3.16 × 10⁻²⁶ to 3.61 × 10⁻³². This result cannot establish
the size of the accumulation error in the late steps.

## Endpoint kick on the fixed CPU mesh

The first build (1795144) stopped at a Fortran symbol conflict with
the mesh density array. In the isolated variant we compute

U = E_old − |p_old|²/(2ρ),  E_new = U + |p_new|²/(2ρ).

The momentum update uses the existing expression. Both energies
refer to the stored momenta. The subtraction and addition use
binary128, with one conversion to binary64 on storing the result.
A per-cell test requires the storage error to be at most 0.501
times the spacing at E_new. The pre-existing binary64 thermal sign
check still applies. The two endpoint minima use binary128 before
conversion to binary64. The comparison still requires a relative
difference of at most 10⁻⁸ or an absolute difference of at most
10⁻²². The conservation thresholds also remain unchanged.

This experimental build affects a periodic, uniform CPU parent.
It changes the arithmetic and can alter later states. No result
from it repairs the old trajectory or the independent Group 434
failure during the flux update on an adaptive grid.

[Build 1795150](results/peak_z9_kick_1795150/) passed the
[two-step check 1795154](results/peak_z9_gate_1795154/precision.json)
in 60.493 seconds of evolution. There were no thermal mismatches.
The maximum energy residual was 3.15 × 10⁻²⁶ with binary64 sums
and 6.98 × 10⁻³² with the wider sums. Neither step samples the
regime in which 1790857 failed. Only the complete evolution can
test whether the original tolerances hold at late times.

## Paired runs submitted to Grammar

Both jobs use 26dbffe2848686cdc0557f095e95118d4e11593f. They start at z = 99
with the calibrated phases in the 100 h⁻¹ Mpc box. The fixed 256³
mesh tests candidate sites before stellar systems form. We include
cooling, heating, metal evolution and the stellar prescription.
Black holes, AGN feedback, dust and radiation transport are off in
these parent runs. A galaxy zoom will require a separate audit.

| Model | Job | MPI ranks | Requested a | Expected GiB |
| --- | --- | ---: | ---: | ---: |
| Baryons only, QUMOND | 1795165 | 16 | 0.1, first crossing | 3.4 |
| ΛCDM | 1795166 | 8 | 0.10003091600664463, matched | 5.2 |

The effective inputs are

* `/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_parent9_82MvtRxJ/effective.nml`
* `/gpfs/kjhan/RAR_QUMOND/runs/peak_parent_z9_1795166/effective.nml`

Each job requests 256 GiB RAM and 18 hours. Each has noutput=1,
tout=1e100 and foutput=fbackup=10⁹, one HDF5 snapshot, no backups
and a 10 GiB file budget. GPFS reported 119 TiB free at submission.
The QUMOND run must pass the transport audit and reach the recorded
first crossing at step 1448. Before ΛCDM evolves, its script checks
the QUMOND job number, revision, executable inputs, logs and snapshot
digests, then reads the HDF5 scale factor. Both the header and the
summary must agree with the target within a relative tolerance of 10⁻¹⁰.
A different epoch requires investigation before comparing the runs.

## Conditional analysis

Revision 557f86f8b15a6e1465dfbffbd4f0571bcb3cd25b checks the new pair in
[peak_z9_pair.sh](tools/peak_z9_pair.sh). Each row requires successful
completion of the preceding job specified in the middle column.

| Job | Depends on | Measurement |
| --- | --- | --- |
| 1795175 | 1795166 | Growth of the gas density contrast at the same sites |
| 1795176 | 1795166 | Comparison with the linear modes from the same seed |
| 1795177 | 1795175 | Gravitational forces after exchanging the gas maps |
| 1795178 | 1795177 | Response to the external field and its spatial derivatives |
| 1795179 | 1795178 | Plot of the response |

All five analyses read existing files and write no new snapshots.
These are submissions. A successful short run does not validate the
z ≃ 9 comparison. Even a successful parent comparison would concern
the growth of perturbations before disc formation. It cannot establish
the radial acceleration relation of a galaxy.

## Independent energy sums on 21 December

The [independent calculation](tools/peak_z9_budget.py) reads the rank
records in their original order. For every interval it sums the state
after flux transport and the first gravity update, subtracts the
initial state and the logged impulse and work, and divides by 256³.
It converts the logged binary64 totals back to the exact values of the
doubles and the binary128 totals directly to decimals. The arithmetic
across ranks uses 60 significant digits. This changes how we reduce
the same diagnostic records. It does not provide a second measurement
of the forces or check a conserved total energy for an expanding universe.

[Grammar 1797632](results/peak_z9_budget_1797632/budget.json) checked
intervals 0–1399 in both runs. Each rank had to provide a subsequent
record for interval 1400. The archived record hashes cover only the
selected diagnostic lines. In the old run 342 energy residuals reached
or exceeded 10⁻²¹. In the replay 339 exceeded the same limit with
binary64 rank totals. Both first exceeded it at interval 933.
When the replay accumulated the very same states and work in binary128,
no interval exceeded the threshold. The maximum absolute error fell
from 2.90 × 10⁻¹⁹ to 5.77 × 10⁻²⁵ in code units.

The number of inconsistent thermal minima fell from 12 to zero using
the original absolute and relative tolerances. The replay still
showed negative internal energy at the intermediate flux stage before
the gravity term. The complete updates had positive minima. No change
to the tolerances was required.

## Full QUMOND calculation at z = 8.99691

[Grammar 1795165](results/peak_z9_wide_1795165/summary.json) completed
1,448 updates in 8 h 51 min 16 s including the checks. The HDF5 header
gives a = 0.10003091600665112. The file contains 16,777,216 leaves and
occupies 3,629,329,768 bytes. No stars or sinks were present. The
maximum relative residual of the gravity solves was 6.16 × 10⁻¹³.

[The complete reduction](results/peak_z9_budget_1797637/budget.json)
agrees with the [run report](results/peak_z9_wide_1795165/precision.json).
In this same evolution, the binary64 sums exceeded the energy threshold
in 387 intervals. Two momentum components each exceeded their limit once.
With binary128 accumulation the largest absolute residuals for mass,
any momentum component and energy were 7.39 × 10⁻²⁰, 3.08 × 10⁻²² and
1.79 × 10⁻²⁴. All passed the original limits. The completed updates
had positive thermal minima and there were no thermal mismatches.

The rms gas density contrast grew from 0.000819 at z = 99 to 1.565.
The largest single-cell density reached 887.49 times the box mean.
The peak depends on the 256³ grid and warrants a test with a smaller
time step. There is no evidence here for a resolved galaxy at the peak.
The [gas expansion measurements](peak_gas_expansion_2026-12-21.md)
use the original positions, irrespective of the final density maxima.

## Sensitivity to the time step at fixed resolution

A change in summation precision cannot measure the integration error
in the rapidly growing peaks. We therefore use the same executable
from 1795150, the same calibrated phases and the same fixed mesh as
1795165. The new step in supercomoving time is 0.02125 instead of
0.0425. The only change to the parent namelist is the safety cap
nstepmax, from 1500 to 3000. No physical prescription changes.
This test has no black holes, AGN, dust or radiation transport.
The stellar prescription, metals, UV heating and cooling remain active.

[Grammar 1797687](results/peak_z9_gate_1797687/transport.json) passed
the first two half steps. Their final clock and gas mass agreed with
the first full step at relative tolerance 10⁻¹⁰. There were no thermal
mismatches. The run used
`/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_gate_half_K1I4JPI5/effective.nml`.
It wrote no snapshot or backup with noutput=1, aout=1.1, tout=1e100
and foutput=fbackup=10⁹.

Job 1797701 uses d43fb470 on 16 MPI ranks at 16 GiB each for up to
36 hours. Its audited input is
`/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_parent9_half_crUBsdBa/effective.nml`
(SHA-256 eb445baa9945145d62da7e057931d814ca68fbbf98a67806eba4e94db3dfa848).
The settings noutput=1, aout=0.1, tout=1e100, foutput=fbackup=10⁹
schedule a single 3.4 GiB dump with no backup. The budget is 10 GiB
with 98 TiB available. The code must reach the earlier comparison
epochs at updates 1242 and 2344, then first cross a = 0.1 at update
2896 within the existing epoch tolerances. It applies the same
thermal and transport checks to every step.

Job 1797702 uses 8ca74e7d after successful completion of 1797701.
It checks both density maxima at both peak positions, counts cells
above 100 times the mean density, compares density, peculiar velocity
and thermal energy fields, and measures changes in C at fixed positions.
It uses one CPU and 12 GiB for up to 15 minutes. Two time steps can
reveal sensitivity at fixed spatial resolution. They cannot determine
a formal convergence order or test spatial resolution.

At 03:47 KST the matched ΛCDM parent 1795166 had started. Grammar
listed 1797701 as pending on priority and 1797702 on afterok:1797701.
No half-step endpoint or matched ΛCDM endpoint was available.
