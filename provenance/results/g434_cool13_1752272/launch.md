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
