# Group 434 force interpolation during startup

Use the same GRAFIC z = 99 particle and gas fields and the two
adiabatic decks from [1751233](results/g434_start13_1751233/launch.md).
The adaptive run had fewer L12 leaves. The initial MUSIC map covered
every traced stencil. Neither result measures what the particle
integrator actually did.

The optional --cic build inserts diagnostics in a private checkout
after the phase patch. It requires a single CPU thread per rank,
native RAMSES IDs, the 2,196 parent points and the same periodic
translation as 1746560. The original L12 cell sets a one-byte tag
before the displacement. The unused ID column of the initial particle
exchange carries this tag. RAMSES assigns ordinary IDs as before.
A bit set shared by MPI reduction must contain exactly 8,994,816 IDs.
No particles are created or destroyed during this startup.

The compiled CPU routines in patch/cuRamses/move_fine.kjhan.f90 and
synchro_fine.kjhan.f90 check the eight neighbouring grids. Each
diagnostic samples the actual logical mask before coarse interpolation.
Count particle visits separately for each stage, invocation, host
level and MPI rank. A failed stencil uses the next coarser level.
An intact stencil hosted at L11 also contributes to the number of
visits below L12. Visits repeat during subcycling. They cannot be
interpreted as distinct particles, independent trials, or force errors.

Run lcdm_g434_birth_build.sbatch REV --cic on Grammar and then
lcdm_g434_adaptive_start.sbatch REV BUILD_ID PAYLOAD_DIGEST --cic.
Check the three source files against an independent reconstruction
and require identical effective decks, initial measurements, printed
energies, final mesh counts and clock summaries to 1751233. Preserve
any discrepancy for investigation. No additional output times apply.
The comparison is restricted to the first coarse update with no cooling
or stellar or black-hole sources.
