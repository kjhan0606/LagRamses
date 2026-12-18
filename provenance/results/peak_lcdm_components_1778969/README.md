# Gas and CDM contributions to the compensated LCDM acceleration

Grammar 1778969 uses the [fixed physical apertures](../peak_fixed_pc_1778776/) at 343 sites at a = 0.01007596192292711. The first attempt (1778965) stopped at the gas tracer lookup. Both LCDM namelists specify index 18. The gas-only branches use index 19. During the refactor, job 1778966 reproduced both the JSON and NPZ hashes from [1778844](../peak_gas_window_1778844/).

For the early calculation pass the revision and 1778776 to peak_lcdm_components.sbatch. For the later calculation pass the revision, the completed LCDM fixed-pc analysis ID and the L13 and L14 LCDM run IDs. The runner checks both source manifests against the fixed-pc analysis. The calculation requires a CDM-only particle inventory, complete tagged leaf coverage, a common epoch and the original zoom geometry. It applies before the formation of stars and sinks.

Each force is the difference of two spherical averages with outer radius 1458 proper pc. Native gas cell masses enter at cell centres. We evaluate the CDM contribution using the particle coordinates, CIC masses at the original mesh origin and CIC masses averaged over eight grid origins. The recorded total acceleration comes from the AMR solution. The archive stores Cartesian vectors in m/s² with axes for site, inner radius and component. Only the AMR arrays already include both sources. To obtain a reconstructed total, add the gas vector to one CDM estimator.

The first four columns of percentages give the L13 to L14 difference normalized by the L14 norm of the same total estimate. The last column compares the native CIC plus gas reconstruction to the recorded AMR field at L14 alone.

| Radius (pc) | Direct + gas | Eight origins + gas | Native CIC + gas | AMR | Native + gas vs AMR at L14 |
|---:|---:|---:|---:|---:|---:|
| 365 | 2.99% | 10.10% | 14.19% | 13.67% | 1.60% |
| 729 | 1.39% | 6.60% | 11.64% | 11.44% | 0.94% |
| 1000 | 1.06% | 5.19% | 10.52% | 10.40% | 0.77% |

At 729 pc the L14 gas rms is 6.87e-14 m/s² and the direct CDM rms is 5.92e-13 m/s². Their ratio is 0.116. This ratio of norms is neither a mass fraction nor a circular-speed decomposition. Native assignment reproduces the recorded field most closely, whereas direct summation shows the smallest change under refinement. Agreement with the stored field at one resolution therefore does not establish convergence. The estimates sample one early density peak with overlapping windows. The simulation has yet to produce a rotating disc at this epoch.
