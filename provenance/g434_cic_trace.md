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

## Adaptive thermal startup

The --cooling option runs only the adaptive case, using the same
trace build and all 60 IC hashes. The completed adaptive run 1751233
supplies the reference deck, gas density and phase signature. The
separate adiabatic replay 1751770 will supply the matched CIC counts.
No conclusion about the replay depends on the cooling job.

The change enables native equilibrium cooling and the Haardt and
Madau background prescription with J21 = 0 and z_reion = 8.5.
Enabling the prescription does not imply a significant external UV
field at z = 99. The thermal solver uses cooling_varmax = 4 and
integrates the FRW proper duration of each subcycle. Gas starts
with primordial H and He in the metal-capable layout. There are
no stellar, black hole, dust or radiation sources. This first update
does not probe feedback or later enrichment.

Check the actual cooling intervals against the nine printed clocks
and the eight finest intervals. The global inventories bracket the
base cooling call alone, after the finer updates. Compare the energy
change only with the accepted base increment. Report the sum of
increments over all 16 calls separately. The leaf counts reconstruct
the AMR volume at the base call. If L13 activates, the L8–12 clock
and volume checks no longer apply and the logs need separate analysis.
