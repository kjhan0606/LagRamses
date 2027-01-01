# Native ΛCDM potential at the first common G451 epochs

The original [gravity timing comparison](../g451_force_clock_pair_1900233/)
measures the change in gas momentum and acceleration when the solver
refreshes the field at the saved scale factor. The new measurement also
samples the native gravitational potential before removing the old
half-kick and after adding the new half-kick. It compares the updated
potential with the original HDF5 value at the same AMR addresses.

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
Grammar build 1919051 precedes staging jobs 1919052 and 1919054. Native
replays 1919053 and 1919055 depend on the corresponding verified inputs.
The [submission](submissions.txt) and [spooled scripts](spooled-scripts.txt)
identify the source and allocation.
