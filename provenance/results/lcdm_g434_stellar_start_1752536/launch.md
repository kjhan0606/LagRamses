# Group 434 stellar startup on Grammar, 1752536

The first coarse update uses the z=99 Group 434 CDM and gas ICs
from 1746560 with the adaptive thermal configuration of 1752272.
Eight MPI ranks share 256 GiB with a two hour limit. The staged
/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_stellar_start_1752536/zoom/effective.nml
passed the pinned SHA-256 check. No snapshots or backups are scheduled
(nstepmax=0, noutput=1, aout=1.1, tout=1e100, foutput=fbackup=1e9).
The planned dump cost is zero bytes with 192004701028352 free at staging.

The initial metallicity is explicitly zero. Hydrogen and helium have
mass fractions 0.76 and 0.24. The mask moved from passive input 1 to 13
and the runtime reported hydro slot 18, a 0.5 cut and minimum level 12.
The provisional efficiency is 0.01, n_star is 1 H per cubic centimetre
and del_star is 200. No Jeans floor was added to this short control.
These thresholds have not been calibrated. Stellar sources and cooling
are enabled. Sinks, AGN, dust and radiation transport are off.

The null prediction before collapse is no star births and agreement
with the thermal control apart from replacing its missing-metal default.
A passing startup cannot establish enriched feedback or late-time convergence.
The tests use the runner's Python 3.13 interpreter (strict zip requires 3.10+).
