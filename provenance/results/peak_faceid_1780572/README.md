# Sampled face agreement on three compute nodes

Grammar 1780572 replayed the first 256³ fixed-grid LCDM update using the
same initial data and diagnostic build as [1780477](../peak_faceid_1780477/).
The script requested eight MPI ranks and 4 GiB per CPU without specifying
a node count. Slurm records the eight-task application step on
`grammar[018-020]`. No simulation snapshot or backup was written.

The deterministic sample contains 2,513 unique faces between grid blocks,
including 46 faces whose two records came from different ranks. All 18
flux components and the limiter coefficient matched bitwise for every
sampled pair. The sample also contains 7, 10 and 6 periodic-wrap faces
in the three directions. Missing-copy and changed-word negative controls
were rejected. The recorded rank logs and their SHA-256 hashes are
preserved here.

Exact host names for individual ranks were not recorded. `topology.py`
therefore enumerates every assignment of eight ranks to three nonempty
node groups using the 46 sampled rank-pair edges. Every assignment has
at least 15 cross-node sampled faces. The inference assumes that each
of the three nodes recorded for the MPI step hosted at least one rank.
It does not claim the exact number of cross-node faces.

The one-step positivity and aggregate face-balance checks passed with
the smaller memory request. The result does not establish agreement for unsampled faces,
other steps, an adaptive mesh or physical temperature convergence.
`artifacts.sha256` covers the archived original run outputs, and
`topology.sha256` covers the independent rank-graph analysis and Slurm
step record.
