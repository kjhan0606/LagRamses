# Group 434 full-physics LCDM checkpoint restart

Grammar jobs 1767877 (isolated relink) and 1767879 (restart gate) completed with exit code 0. The native binary was relinked against the verified full-physics donor 14dd979a67368a23a7b1e731975aa41fe7baa732 with HDF5 adaptive-birth tracer restoration from 4dfbb36ec94bcf4e681baac6079f4d195aa4074a. The gate restored the z≈86 checkpoint from job 1767665 with saved Hilbert ownership.

- Saved conserved tracer mass: 0.00012409386683746575 in code units.
- Restored tracer mass: 0.00012409386683744973 (relative difference 1.29e-13). Saved and restored tracer-fraction extrema agree exactly in the recorded precision, including the small numerical excursions outside [0,1].
- All four tree audit records contain 75,559,226 CDM particles. Transient ownership/leaf-map mismatches immediately after movement clear before force evaluation at both audited stages. The audit passes with zero failures. Aggregate particle fingerprints do not constitute an exact individual identity enumeration.
- Native level-8 FFT solves completed and the run reports `Run completed`. The gate created no new output snapshot or backup.

The archive includes the effective namelist, trace, original input and artifact hashes, tree summaries and the pinned relink patch. The full z≈86 donor checkpoint and native executable remain at the absolute paths recorded in the manifests. This is a restart validation, not a later-epoch science comparison. Job 1767881 was held in Slurm at the time of inspection and depends on the QUMOND z66 continuation.
