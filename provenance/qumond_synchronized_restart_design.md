# Synchronized HDF5 restart for the QUMOND zoom

Astra reviewed the restart path after the Group 434 first-step and two-node tests. The current runtime requires a fresh start. The restart must resume the same gas, stellar, and black hole evolution through the allocation boundary.

## Checkpoint epoch

Use the HDF5 snapshot at coarse-step entry after the previous interval has completed both gravity kicks, mesh refinement, and the stellar and sink source transactions. The call to dump_all in amr_step.jaehyun.f90 precedes the new evolution_begin call. Store the completed force time and source generation alongside the next coarse-step number. Check that no transaction is open at the checkpoint. Restore the output index and preserve the conservation bookkeeping normally performed by update_time at the start of the next step. Suppress a duplicate write of the checkpoint at that same epoch.

Require the same cosmology, box, grid parameters, source options, MPI size, and Hilbert ordering in the first implementation. Validate the proper time against the stored value after rebuilding the FRW clock. Retain the previous time step, particle IDs, stellar birth times, initial masses, and committed SSP ages. Retain physical sink IDs, masses, momenta, and pending AGN energy. The restart may contain stars born at the saved proper time with zero committed age. The GRAFIC-only admission checks for an empty catalogue apply to fresh starts.

## Distributed restore

The same-rank HDF5 reader currently replicates the global mesh on each rank. Use the existing streamed reader and preserve the saved ownership. The writer stores the rank counts in ngrid_per_cpu and npart_per_cpu. Use the rank blocks for ownership and retain enough precision in the Hilbert bounds for the selected maximum level. The current writer converts the bounds to double precision. A deep refinement level can exceed the number of key bits represented exactly by a double. Verify the restored partition before selecting the matching native particle and sink clouds.

Rebuild the local stencil, both Poisson fields, and the interpolation weights from the restored source. The restored gas and particles already contain the completed kicks and feedback. Preserve the time level and do not reapply either transaction. Check the physical sink inventory and the global mass of the sampling clouds for each sink.

## Verification

Compare an uninterrupted trajectory with a branch restored from an identical HDF5 snapshot. Use the same rank count and compare cell states at matching AMR coordinates and particle states by physical ID. Compare the SSP ages, the per-sink Bondi receipts, the recorded AGN energy, the gas and element budgets, the force residuals, and the sequence of synchronization times. Include at least one adaptive mesh change and active AGN heating across the restart. Measure peak resident memory on each rank during a full-size reader test before using the split integration at zoom scale.
