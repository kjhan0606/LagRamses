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

## Particle lists at base cooling

At the L8 cooling call, L9 has completed its subcycles and has merged
its descendants. L8 has yet to move its own particles or merge L9.
The global inventory traverses every active grid, counting unique slots
per rank and flagging subsequent visits. An L12 slot can appear on
L11, L10 and L9 through list concatenation in merge_tree_fine. The
inventory skips reception grids.

The --tree build inserts a second traversal into the private copy of
diag_eint.f90. It uses the same 9caad93 source, phase and CIC patches.
It records counters only at base cooling. For each slot, start at its
finest active list and follow father links to L9. Require the back link
through son and identify the owner class from full active and reception
grid lists. Store the next expected active grid for that slot. Every
subsequent active visit must match that grid. Thus same-level repeats,
unexpected branches and missing active ancestors fail the test. Check
internal previous pointers and the declared tail without assuming that
a concatenated child sublist ends in a null pointer.

The ten counts per rank and level are first visits, expected active
revisits, reception gaps, unexpected revisits, invalid slots, previous
pointer errors, tail errors, parent errors, owner errors and unconsumed
expectations. The last counter is reported at L8. Require the last
seven to vanish, identical before and after counts and the final move
population of each rank at each level. Across each parent boundary,
active revisits plus reception gaps must account for every deeper
slot on that rank. The original V1 repeated-slot count must equal
the independently verified active revisits. Without --tree, the
original rejection of any repeats remains in effect.

The new executable must reproduce 1751862's printed step, clocks,
CIC counts and both inventories. These checks cannot establish
force convergence or prove global ID uniqueness after transport.
