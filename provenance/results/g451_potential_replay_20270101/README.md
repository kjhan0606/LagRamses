# Native ΛCDM potential at the first common G451 epochs

The original [gravity timing comparison](../g451_force_clock_pair_1900233/)
measures the change in gas momentum and acceleration when the solver
refreshes the field at the saved scale factor. The new measurement
compares the refreshed potential after the new half-kick with the
original HDF5 potential at the same AMR addresses. Before the old
half-kick, the density assignment has already reused the in-memory
potential array for the refinement map. The potential difference uses
the HDF5 field as its reference. The first spooled version also stores
the refinement buffer in the before record. The current reader ignores
that column and reports only the comparison using the checkpoint.

The two replays use the validated ΛCDM checkpoints at redshifts 58.8322
and 48.9821. Each uses eight MPI ranks and one diagnostic update. The
effective decks use a future output scale factor of 1.1 and suppress
the periodic dump and backup clocks. The jobs publish compact cell
measurements and restart checks. The report gives the change in
potential after removing the mean offset at each sampled level.
A full gas confinement comparison requires the potential over each
candidate volume. The sampled cells establish the timing correction
for the native fields.

The synthetic regression checks a known half-kick, a constant potential
offset, a change in relative potential, and earlier force-only records.
The [submission](submissions.txt) and [spooled scripts](spooled-scripts.txt)
identify the original five jobs. We [cancelled the queued sample replays
before they started](superseded.txt) after verifying the broader
[confinement replay](../g451_well_clock_1919072/README.md). Grammar job
1919072 covers both epochs and samples the selected density peaks
throughout the volumes used in the confinement test. It depends on the
validated candidate search and the build that samples the stored field
before refinement reuses the potential array.
