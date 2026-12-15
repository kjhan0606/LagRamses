# Group 434 startup on Grammar

Job 1751233 uses eight MPI ranks, 256 GiB and a two-hour limit.
The two effective input files inspected at startup are

- /gpfs/kjhan/RAR_QUMOND/runs/g434_start13_1751233/fixed/effective.nml
- /gpfs/kjhan/RAR_QUMOND/runs/g434_start13_1751233/adaptive/effective.nml

The L8–12 ICs start at z = 99 with a ceiling of L13, FFTW on the
base mesh and a fatal fine-grid convergence check. This adiabatic
test carries primordial H and He and mask slot 18. Cooling, star
formation, feedback, black holes, dust and radiation are inactive.
The adaptive run replaces fixed IC support with the mask and mass
threshold. Both stop at nstepmax = 0. Each has noutput = 1 with
aout = 1.1 and tout = 1e100, foutput = fbackup = 1000000000.
No reachable dump or backup, hence zero bytes of scheduled output.
Free space at launch was 194651172634624 bytes.

The preceding job 1751229 stopped in OPEN on unit 34 (exit 43).
Both decks now give an explicit absent filename for the unused legacy
table. The executable passed command and link parity against the z99
reader. This record covers launch only.

## Fixed IC support

The fixed run passed the first-step checks at a = 0.01108. The reader
counted 75,559,226 CDM particles including 56,748,992 from L12 across
the entire box. Neither count measures the population inside the final
halo. The solver reported nine fine clocks, one coarse update, no L13
grids and 18 clean NaN checks. The cooling and feedback modules stayed
off. The archived fixed/run.log.gz expands to the original log.
The adaptive branch requires a separate phase and density comparison.

## Matched endpoint

Grammar 1751233 completed in 44 min 30 s. Both branches passed the
startup audit with no dumps or backups. Grammar 1751543 verified
the input manifests and both raw logs. The initial density reports,
particle counts and 16 rank signatures agree, as do all nine printed
clocks through a = 0.01108. Each run passed 18 NaN checks.
The printed main-step energies and conservation diagnostics agree
at the precision of the log. These checks cannot establish equality
of the evolved fields.

| Leaf cells | Initial | Fixed IC support | Adaptive |
|---|---:|---:|---:|
| L8 | 16,736,572 | 16,727,318 | 16,736,172 |
| L9 | 136,722 | 183,551 | 137,440 |
| L10 | 432,708 | 466,161 | 435,648 |
| L11 | 1,504,232 | 1,629,105 | 1,529,149 |
| L12 | 56,748,992 | 67,536,952 | 57,632,280 |
| L13 | 0 | 0 | 0 |

The global oct totals imply eight cells per grid minus one covered
cell per finer grid. The adaptive mesh ends with 9,904,672 fewer
L12 leaves than the fixed IC map branch. Both totals exceed the
initial count. A fixed input map still allows mesh expansion.
The difference motivates a spatial check of the evolved target
region before extending the run. Neither case exercises L13.

The [displacement test](displaced_1751560/README.md) checks the
initial raw footprint separately. To reproduce pair.json, run
python3 ../../tools/lcdm_g434_pair_report.py . from this directory.
The tool checks the uncompressed log hashes in artifacts.sha256.
The full raw inputs and executable remain in the original GPFS run.
