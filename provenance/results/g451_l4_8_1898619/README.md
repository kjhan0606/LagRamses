# Eight-rank reference for the direct restart of G451 on 128 ranks

[Job 1898619](slurm.psv) used the [same checkpoint and build](parents.sha256) as the [earlier reference](../g451_l4_8_1897531/). On three shared nodes it advanced from step 572 to step 576 in [four updates](restore.txt) of 218.85, 207.31, 211.91 and 216.88 seconds. Slurm recorded 1,098 seconds including input, output and verification. The [final snapshot](summary.json) has 52,667,847 leaf cells, 51,043,042 dark matter particles, no stars and no black holes. The [particle counts](header.json) agree between the text header and HDF5 file.

The [repeatability check](../g451_l8_repeat_1898701/) compares recorded quantities with the previous eight-rank run. The temporary file of 17,016,541,928 bytes at step 576 is still required by [job 1898620](../g451_l128_1898609/continuation.psv) for a spatial comparison with job 1898618. The main calculation uses a separate directory. The trial redshift of 58.617 refers to a replay of the earlier checkpoint.

Check the compact files with `sha256sum --strict -c grammar.sha256 evidence.sha256`.
