# FDM transport with free and common frozen gravity

Grammar job 1766341 completed in 40 seconds and passed the input and
output checksum checks. The replay uses the archived initial waves and
all 13 matching intervals from the live composite and uniform runs.
The comparator is the uniform 128 cubed discrete-Laplacian FFT.
The Python composite uses the native finite-volume face conductances,
coarse transverse reconstruction, and Crank–Nicolson substeps. Its
first signed and unsigned interface exchange reproduced the original
native log within 1.2e-5 in relative terms using the rounded archived
hbar coefficient.

The replay evolves the wave with the kinetic operator alone or adds a
fixed kick. For the fixed kick both meshes sample the same periodic
potential reconstructed from the initial uniform gas and wave densities.
The largest absolute fixed kick phase is 0.00393 rad per step.
The uniformly sampled column uses coincident fine wave samples and
Fourier-interpolated coarse wave samples from the same uniform seed.
The other columns use the original and fine-phase-interpolated AMR
initial states.

| Force-change difference on the fine side of the interface | Repeated phase | Interpolated phase | Uniformly sampled wave |
| --- | ---: | ---: | ---: |
| First kinetic half step | 0.00873% | 0.00150% | 0.000353% |
| All free steps | 0.2219% | 0.03808% | 0.00896% |
| All steps with the shared frozen potential | 0.2219% | 0.03811% | 0.00903% |
| Archived independently evolved gas-wave gravity | 5.028% | 5.010% | unmeasured |

Each entry subtracts its own initial force before comparing with the
uniform solution of the same experiment. All entries use the RMS final
force of the archived live uniform gas-wave solution as the denominator.
The replay force change comes from wave density because the gas does not
evolve. The last row includes both evolving gas and wave sources.

The control shows that kinetic transport and the common initial kick
produce small discrepancies compared with the live calculation. The
initial phase correction reduces the free transport difference without
a comparable reduction in the independently evolved gas-wave calculation.
The findings motivate a direct comparison of the potential presented
to the wave kick on each level, the gas and FDM density delivered to
Poisson, and the epochs of those fields. The comparison does not yet
separate these mechanisms. No new simulation snapshots or backups
were created.
