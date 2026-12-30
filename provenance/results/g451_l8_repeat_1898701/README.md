# Effect of node placement on the eight-rank G451 reference

[Jobs 1897531 and 1898619](slurm.psv) used the same eight-rank input, executable, namelist, Hilbert domains, physics tables and runtime settings. Slurm placed the first on two nodes and the second on three. [Job 1898701](job.sbatch) compared the logs of both runs before and after the AGN and cooling routines at each of steps 572–575. The extra call at the output time belongs to the final gravity evaluation.

The [comparison](comparison.json) found identical expansion factors, gas masses, cell counts, particle counts and repeated visits across levels. Neither run had a repeated slot on the merged live lists. Over the 16 comparisons the maximum relative differences in energy, tagged gas mass and the components of net gas momentum were 1.39 × 10⁻¹⁶ or less, 1.93 × 10⁻¹⁶ or less and 1.85 × 10⁻¹¹ or less, respectively. The maximum absolute difference in a momentum component was 4.24 × 10⁻²² in code units. Every comparison passed the original tolerances.

The [first](1897531.json) and [second](1898619.json) output summaries match byte for byte. The HDF5 file digests differ. The earlier dump was [removed after its spatial comparison](../g451_l4_check_1897595/cleanup.json). The saved data cannot distinguish a metadata change from a change in the fields, or establish a causal role for the number of nodes. The [new reference](../g451_l4_8_1898619/) is available for the separate 128-rank comparison.

Check the files with `sha256sum --strict -c grammar.sha256`. The [restart guide](../../g451_mpi_restart.md) describes which error checks depend on the partition.
