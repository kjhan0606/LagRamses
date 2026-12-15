# DDO 133 tracer gas with halo gravity on density perturbations

Grammar 1754110 used revision 64145f7. This run supersedes 1754103. The previous radial momentum equation included the halo in the equilibrium speed but omitted the acceleration of the density perturbation by that same halo. Both terms now use inward acceleration g = g_b + V_h²/R in DC14. For QUMOND the field solver supplies the full acceleration and the halo term vanishes. The additional momentum source is −δΣ V_h²/R. A circular equilibrium test with δΣ = 0 cannot detect this omission.

The [original setup](../ddo133_tracer_1754103/README.md) defines the external gravity, isothermal tracer, initial pressure profile and 5 Myr forcing ramp. Each forced DC14 run was repeated with halo gravity folded into the monopole. All [18 comparisons](products/split.csv) of complex third harmonics agree exactly at stored precision. This checks the source convention. It does not validate the complete gas model.

| Time (Myr) | Six-ring contrast norm (km/s) | Relative shift from linear response |
|---:|---:|---:|
| 10 | 0.492 | 0.24% |
| 20 | 1.079 | 1.15% |
| 30 | 1.580 | 2.47% |

The table uses 0.5 arcsec radial steps, 256 azimuths and the fine gravity mesh. The linear reference is the symmetric response to ±1% forcing at the same elapsed time. The signal is intrinsic to the prescribed tracer. No observed velocities, beam averaging or self-consistent galaxy formation enter. These short transients cannot establish a stationary state or validate the [stationary series](../ddo133_cubic_1754097/README.md).

[Summary](products/summary.csv) · [Conservation](products/audit.csv) · [Correction and resolution checks](../ddo133_split_check_1754115/README.md)
