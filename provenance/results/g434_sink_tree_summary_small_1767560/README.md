# AMR leaf ownership follow-up on the eight-rank sink fixture

Grammar build 1767547 adds a second owner classification using each particle's native leaf index. The summary now measures the stored `cpu_map` of that leaf and evaluates the Hilbert owner of the leaf centre independently of the particle coordinate. A bounded record logs the concrete IDs and coordinates whenever those assignments differ.

Grammar job 1767560 repeats the exact and aggregate eight-rank fixture after one accepted step. Both rebuilds preserve the 3069 and 3107 particle populations and the fingerprints agree with the full records. No particle is outside the grid, in a refined cell, below levelmin, in a reception list, or inconsistent with either the leaf map or leaf-centre owner. The original point-coordinate owner also agrees in the small fixture. The actual Group 434 seven-particle classification needs the same diagnostic at the full count. No snapshots or backups were written.
