# Group 434 adaptive cooling at z = 99

Grammar 1751862 runs one adaptive startup on eight CPUs with 256 GiB
and a two-hour limit. The actual deck is
/gpfs/kjhan/RAR_QUMOND/runs/g434_cool13_1751862/adaptive/effective.nml.
The deck differs from 1751770/adaptive only in the thermal settings.
The [design](../../g434_cic_trace.md) lists the native FRW clock,
primordial composition, integrated energy checks and trace selection.

The L8–12 GRAFIC fields have a ceiling of L13. The base solver uses FFTW.
Fine convergence failures are fatal. Metal tracers include primordial
H and He. Star formation, stellar feedback, black holes, AGN, dust
and radiation transport remain off. The first update uses nstepmax = 0.
With noutput = 1, aout = 1.1, tout = 1e100 and foutput = fbackup =
1000000000 the run schedules zero dumps and backups, totalling zero
bytes. Free space at launch was 192545179041792 bytes. This record
covers launch only.
