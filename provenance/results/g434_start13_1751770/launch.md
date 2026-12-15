# Group 434 interpolation diagnostics

Grammar job 1751770 runs two serial startup cases on eight CPU ranks
with one thread each, 256 GiB and a two-hour limit. The code checks
the [build](../g434_birth_1751717/README.md), particle tag inputs,
reference phases, compiler arguments and effective decks. Each of
the following files matched its counterpart in 1751233 byte for byte.

- /gpfs/kjhan/RAR_QUMOND/runs/g434_start13_1751770/fixed/effective.nml
- /gpfs/kjhan/RAR_QUMOND/runs/g434_start13_1751770/adaptive/effective.nml

The GRAFIC L8–12 initial conditions start at z = 99. The cap is L13.
An FFTW base solve and fatal multigrid checks apply. Both runs use
adiabatic gas with primordial H and He, the marker in slot 18 and
no cooling, star formation, feedback, sinks, dust or radiation.
The endpoint is the first coarse update with nstepmax = 0.
Both schedules use noutput = 1, aout = 1.1, tout = 1e100 and
foutput = fbackup = 1000000000. There are no reachable dumps
or backups and zero scheduled snapshot bytes. Free space at
startup was 192684782256128 bytes.

The [diagnostic](../../g434_cic_trace.md) separates a coarse host
from an incomplete fine stencil. This record covers launch only.
