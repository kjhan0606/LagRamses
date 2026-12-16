# Joint BIMOND force closure and sensitivity to data errors

Grammar job 1765050 completed in nine seconds and the input and
output checksums passed. Using lagCAMB revision b9a38fe, the job
reuses the [eight coupled endpoints](../bimond_coupled_1764167)
and the [summed-force history check](../bimond_current_memory_1764833).
The job reproduces the independent [rank diagnostic of job
1765047](../bimond_joint_force_1765047) before adding sensitivities.
No simulation snapshots are written.

The analysis fixes initial radiation and relative volume, and their
first rates. At each endpoint it conditions on both dust counts and
coordinate drifts. The map from the remaining initial-state freedom
to the two forces has rank two at all eight endpoints. This rank
persists when we add the two proper density contrasts and the
relative volume rate. Adding the twin lapse leaves one independent
response, with a residual of 0.164 to 0.860 per cent of the
Frobenius norm of the two-row force operator. Adding only the two
earlier drifts to the current data leaves a 0.0105 to 0.0402
per cent residual and a second force direction above the \(10^{-8}\)
criterion in every case.

Combining the endpoint proper densities, relative volume rate and
twin lapse with the previous drifts determines the full diagnostic
state on these histories. The normalized measurement matrix has
rank 12 and minimum singular value \(6.10\times10^{-7}\) to
\(3.15\times10^{-6}\). The joint force reconstruction amplifies the
worst direction of row-normalized input noise by 88.8 to 651.5,
relative to the Frobenius norm of the full force operator. The
values use unit input rows in the archived initial coordinates.
The calculation does not select primordial modes, establish
stability, or supply evolved metric inputs to lagRamses.
