# Acceleration differences with identical initial gas

Grammar 1777754 compared QUMOND with a baryon-only Newtonian control
at a = 0.01007596192292711. Both runs read the same IC directories
on L8–14. The executable is identical and the effective namelists
differ only in use_mond. Both masks select 30,114,000 L14 cells.
After excluding five layers the common sample has 28,070,328 cells.
We compare differences of the three acceleration components over
fully covered paths. A spatially constant acceleration cancels.

| Cells apart | Q/N rms, all paths | Q/N rms, interior | Interior cosine |
|---|---:|---:|---:|
| 1 | 8.11057 | 8.10908 | 0.993605 |
| 4 | 8.10957 | 8.10903 | 0.993607 |
| 16 | 8.10904 | 8.10886 | 0.993615 |

This ratio is specific to this peak and epoch. The fields evolve
separately. The [gas comparison](../peak_nested_gas_1777882/) bounds
the density differences in the selected windows. The control has no
CDM. A local interface cut cannot establish AMR force convergence.
