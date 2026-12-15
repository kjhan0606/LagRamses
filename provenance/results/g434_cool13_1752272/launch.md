# Group 434 thermal replay with per-slot ancestry

Grammar 1752272 started on grammar071 with eight single-thread ranks,
256 GiB and a two-hour limit. The active file is
/gpfs/kjhan/RAR_QUMOND/runs/g434_cool13_1752272/adaptive/effective.nml.
It matched the effective namelist of 1751862 byte for byte. The staged
input manifest passed, including the executable from build 1752249.
The z=99 GRAFIC CDM and gas fields span L8 through L12 with an L13 cap.
The same FFTW base, fatal multigrid checks, thermal physics and integrated
clock apply. Stars, sinks, AGN, dust and radiation transport stay off.

The first coarse update uses nstepmax=0, noutput=1, aout=1.1,
tout=1e100 and foutput=fbackup=1000000000. No snapshots or backups
are scheduled, for zero dump bytes. Free space was 192366451359744
bytes. This record establishes launch only.

## Completed in 22 min 13 s

Both manifests passed after the run. No snapshot or backup directories
were present. Before and after cooling, the census found 75,559,226
unique particle slots across ranks and 173,769,050 local ancestor
revisits. MPI reception regions account for all 9,794 missing visits
in the earlier level-weighted estimate of 173,778,844. The gaps were
9,223 at L9, 451 at L10 and 120 at L11. Every rank passed the pointer,
ownership and per-level move checks. The step, force visit counts,
clocks and both inventories reproduced job 1751862.

This resolves the local traversal accounting discrepancy for this first
coarse update. It does not prove global ID uniqueness, convergence of
the acceleration or L13 accuracy. No L13 grids were populated.
