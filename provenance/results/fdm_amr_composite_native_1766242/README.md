# Live two-level composite FDM evolution with gas and gravity

Grammar 1766242 tested the shared coarse–fine wave
Hamiltonian in lagRamses on the same fixed periodic L6–L7
patch as the previous FDM tests. CPU build 1766238 used
revision `47a81150`. Both the native and composite branches
used one rank, identical initial density and velocity modes,
and the same binary. The default calculation reproduced the
archived AMR density at the registered tolerance. Both gas
and wave clocks accepted the same 13 parent intervals and
reached scale factor 0.0101. The composite branch advanced
290816 leaves, including 32768 fine leaves. Each kinetic
half step coupled 6144 shared coarse–fine faces.

Both gravity levels have computed their potentials before the
synchronous wave update. The composite DKD advances one leaf
field and applies the potential of each leaf once at the
accepted interval. It uses the same frozen-potential convention
as the paired native update, without a new midpoint Poisson
solve. This experiment therefore includes coupled gas and
self-gravity while retaining the existing split in time.

The largest recomputed relative CN residual was 1.20e-16.
At every resolved half drift the signed midpoint interface
flux accounted for the fine mass change within 2.28e-16
code mass units. The composite run's global FDM mass drift
was −1.11e-16. Integrating the signed flux gives a fine-region
gain of 1.9982564e-7, consistent with the measured snapshot
gain. The largest kick-induced leaf norm change was 2.55e-21.

| Region | Native AMR discrepancy | Composite AMR discrepancy |
| --- | ---: | ---: |
| Fine interior | 7.403% | 4.724% |
| Fine interface | 7.516% | 5.120% |
| Coarse interface | 1.159% | 1.095% |
| Coarse exterior | 0.80934% | 0.80936% |

These are RMS discrepancies in the final reconstructed
acceleration normalized by the matched uniform 128³ wave
reference in each region. Both use the same conservative
density projection and Poisson force reconstruction. In the
fine-interface band, subtracting each evolution's initial
acceleration changes the discrepancies to 7.479 and 5.028
per cent of the reference final acceleration RMS, respectively.
The composite wave integration improves the refined-region
agreement but leaves a significant force discrepancy.
The test covers one fixed patch, a single MPI rank and one
time and spatial resolution of the coupled problem. It does
not establish native spatial convergence, adaptive or MPI
readiness, or galaxy rotation-curve accuracy.

Astra 6.3 reviewed the placement of the common clock update,
phase sign, residual and midpoint current checks. The prior
standalone free-wave benchmark supplied an independent test
of the spatial operator. The coupled case here verifies live
leaf geometry, affine consistency and the shared current
at all half drifts.

Slurm reported exit 0 for the build and experiment. Input and
artifact checksums passed. The four HDF5 dumps total
270284672 bytes. No backups were written.
[Native diagnostics, mass and force comparisons](composite.json).
