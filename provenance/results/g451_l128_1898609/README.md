# The 128-rank G451 ΛCDM trial at redshift 58.832

Job 1896551 read a copy of the step 572 snapshot that had already been [redistributed on 128 ranks](../g451_repack_1896533/). [Slurm](slurm.psv) records a successful MPI step and a failed batch job. The [original comparison](reported.json) rejected four values, all in column 29. This column counts visits to particle slots the diagnostic has already traversed. Those visits depend on which grids belong to the local domain when the code links the finer lists to the coarser lists.

Job 1898609 compared the two inputs by coordinates and by particle identity. It then applied the [previously tested checks](../g451_visit_diff_1897017/) to the archived logs, without integrating the equations again. Its [cell comparison](cells.json) found 52,667,756 leaves, of which 30,824,493 met the tracer cut. The relative L₂ differences in velocity and gravitational acceleration were zero in both samples. The [particle comparison](particles.json) found every one of the 51,043,042 dark matter IDs exactly once in each file. Positions, velocities, masses and refinement levels all agreed.

During updates 572–575 the merged particle lists had zero repeat visits both before and after the AGN routine. In the all-level traversal during cooling, the differences in visits were 6,049, 6,049, 6,059 and 6,070. Within each run the counts stayed fixed across cooling. All [other quantities](comparison.json) met the original tolerances. The largest fractional differences in gas mass, energy and tagged gas mass were 2.58 × 10⁻¹⁴, 1.22 × 10⁻¹³ and 2.33 × 10⁻¹³ respectively.

| Quantity | 8 ranks | 128 ranks |
| --- | ---: | ---: |
| First coarse update in seconds | 210.54 | 30.87 |
| Next three updates in seconds | 614.51 | 66.34 |
| Core hours for those three updates | 1.366 | 2.359 |

The last three updates span the same interval in ln a. The larger allocation advanced the gas 9.26 times faster and used 1.73 times as many core hours. Job 1896551 waited just over four hours before starting. It wrote no final snapshot, so the cell and particle comparisons apply to the input only.

## Direct restart

The [next two jobs](continuation.psv) use the original eight-rank file and the same tested HDF5 reader. Jobs [1898619](8/policy.txt) and [1898618](128/policy.txt) each request a temporary output at step 576. The reference output from the previous [8 versus 32 comparison](../g451_l4_check_1897595/) had already been removed after its evaluation. Job 1898620 depends on successful completion of both new runs and will match the evolved fields and particle states. The main ΛCDM calculation and the current QUMOND continuation keep their previous allocations.

Check the records with `sha256sum --strict -c grammar.sha256 continuation.sha256`.
