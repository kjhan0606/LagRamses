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
