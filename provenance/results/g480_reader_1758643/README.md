# Repeated refinement buffers in the Group 480 reader

Grammar 1758643 used 65f29511 and the isolated build 1758636 at c1377734. The pinned lagRamses source 9caad937 has the same particle instrumentation as the [reference reader](../g480_reader_1758575/README.md). The [existing patch](../../tools/g434_fixed_map.patch) skips the optional final smoothing loop after initialization for a fixed GRAFIC map with ivar_refine = 0. The initial buffer and mandatory nesting operations remain active.

The byte-identical namelist and [target list](../g480_reader_1758575/target.xyz) produced equal initial leaf counts, unit mass, the same particle signatures and the same five logged expansion factors from 0.02000 through 0.02216. The largest fine-solver residual was 9.123 × 10⁻⁵ in both runs. No snapshots or backups were written.

| Level | Initial grids | Reference after first step | Control after first step |
|---|---:|---:|---:|
| 8 | 2,097,152 | 2,097,152 | 2,097,152 |
| 9 | 59,354 | 72,192 | 59,354 |
| 10 | 280,721 | 319,869 | 280,721 |
| 11 | 1,615,396 | 1,888,179 | 1,615,396 |

Repeated optional buffering accounts for the 16.89% increase in L11 grid count in this one-step test. Matching counts alone do not establish cellwise identity or force accuracy. The control patch is confined to this diagnostic build. A production zoom needs refinement that follows the evolving particles.

[Comparison](mesh.json) · [Reader](reader.json) · [Log](run.log.gz). The manifest refers to the uncompressed log.
