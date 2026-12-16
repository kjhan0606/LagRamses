# Resolution and phase of the early QUMOND response

## Main result

The two hydrodynamic methods agree more closely on the finer mesh. That agreement alone would underestimate the sensitivity to a change of mesh. For the signed modes with 7 < |j| ≤ 15 the difference between methods falls from 7.97 to 1.59 per cent of one fixed norm. Doubling the mesh changes the response by 6.27 per cent for local Lax–Friedrichs (LLF) with minmod slopes and 7.74 per cent for HLLC with monotonized central (MC) slopes. Phase differences supply 46.78 and 53.94 per cent of the squared distance between methods at the two resolutions. We do not infer the continuum error or a preferred method.

The calculation follows the [64 cubed comparison](../paired_stream_1761717/README.md) with the same gas and primordial phases. Each pair evolves the same baryons under Newtonian gravity and QUMOND without cold dark matter. The background expansion, initial pressure, time steps and fixed refined region are identical. Both pairs evolve total energy during transport. We use a base mesh of 64 or 128 cells per side with one refined level inside the central quarter along each axis. The runs cover 68 steps from redshift 49 to 46.88733, or 8.246 Myr. The test precedes galaxy formation. The gas contains no cooling, star formation, feedback or metals. No galaxy rotation curves or live cold dark matter comparison enter these measurements.

## Distance and phase

Average each gas density over 32 cells per side, divide by the spatial mean and subtract unity. Define D as the Fourier transform of the QUMOND contrast minus the Newtonian contrast. The denominator for all distances within one band is the norm of D for LLF with minmod at 128. The two signs of each spatial frequency enter the norm. There are 12,728 signed modes in the band above 7 through 15.

| Comparison | 0 < j ≤ 7 | 7 < j ≤ 15 | 10 < j ≤ 15 |
| --- | --- | --- | --- |
| LLF minmod, 64 versus 128 | 0.124 | 6.27 | 10.57 |
| HLLC MC, 64 versus 128 | 0.131 | 7.74 | 12.75 |
| HLLC versus LLF at fixed minmod, 64 | 0.445 | 7.14 | 9.25 |
| MC versus minmod at fixed HLLC, 64 | 0.462 | 9.10 | 13.53 |
| HLLC MC versus LLF minmod, 64 | 0.169 | 7.97 | 13.25 |
| HLLC MC versus LLF minmod, 128 | 0.030 | 1.59 | 2.62 |

Entries are percentages. The highest frequency column is a subset of the middle column. The [full transform](analysis/replay/factorial.csv) also gives the interaction between method and resolution. Its norm is 6.97 per cent in the middle band. Adding the two sensitivities in quadrature has no basis here.

For two complex values u and v the squared distance per mode is the sum of the squared amplitude difference and 4|u||v| sin²(Δφ/2). Set the latter term to zero if either amplitude vanishes. In [phase.csv](fields/phase.csv) distances and changes in norm use fractions of the common LLF reference norm. The phase fraction instead divides the sum of the phase terms by the summed squared distance for the comparison. No uniform rescaling can remove the phase term. The phase fractions describe differences in predicted density fields, without assigning the errors to either solver or measuring an offset in a galaxy.

## Execution and verification

The [accounting](accounting.psv) preserves the two failed allocation records for Grammar 1761804 and the successful simulation steps. The original comparison of the two-step history mistakenly passed level 6 to the parser at level 7. The [original verifier](runs/original.py) and [corrected verifier](runs/provenance/tools/paired_stream_pair.py) differ only in the level argument. Both runs had already written complete logs and cell records. We left the original outputs and review flags untouched.

Jobs 1762212 and 1762222 compared the original hashes and independently repeated the two-step and 68-step checks. The short audits were byte identical to the previous two-step records. Both 68-step histories reproduce the corresponding two-step phases. The maximum restricted mass drift is 2.23 × 10⁻¹⁶ or less, and the largest true Poisson residual is below 10⁻⁹ in both runs. No final leaf lies below the initial entropy minimum. See the [Newtonian](newtonian/n68/audit.json) and [QUMOND](qumond/n68/audit.json) audits. The maximum absolute phantom imbalance for QUMOND is below 2.79 × 10⁻¹⁶. No snapshot or backup was requested or written. The unsuccessful dependency of analysis 1761812 was replaced by job 1762232 after both audits cleared.

Grammar 1762232 checked the earlier tables before evaluating 28 comparisons. Job 1762264 returned to both native 128 cubed density arrays, restricted deviations from unity with extended precision and used real Fourier transforms with multiplicity weights. The largest absolute difference for 112 shared dimensionless entries was below 5.7 × 10⁻¹³. The 32 cubed [density contrasts](fields/fields.npz) and [independent calculation](fields/paired_stream_phase.py) suffice for all rows above.

## Reproduction

Verify the archive with `sha256sum -c archive.sha256`. Use `bash rebuild.sh /absolute/path/to/a/new/directory` on a Grammar Slurm compute node. A single CPU and 1 GiB suffice for the analysis of the portable fields. The script checks all 28 rows. The raw parent manifests refer to the original GPFS runs, including cell records outside the compact archive. The subdirectories record the exact source revisions, job scripts, namelists, compressed logs and correction history. A replay from the common density contrasts checks the measurements, without rerunning the hydrodynamic simulations.
