# Spatial sensitivity of density growth from the same reversed long waves

Grammar 1779633 compared [64³](../peak_grid_long_1779568/) with 256³
(run 1777188) in a 100 comoving Mpc/h box. Both evolved the same
[250 input modes](../peak_grid_long_ic_1779525/) with QUMOND for 621
steps to a = 0.020007157295234. The [64³ energy check](../peak_parent_energy_1779603/)
found positive thermal energy in every final cell and a minimum of
0.20150 km²/s² per unit mass. The coarse snapshot occupied 96 MiB
in logical size. Rank logs and HDF5 data remain under
/gpfs/kjhan/RAR_QUMOND/runs/peak_grid_long_1779568. The local run
metadata can be checked with sha256sum --ignore-missing -c artifacts.sha256.

For each grid subtract the initial density contrast from the final
field. The phase comparison places both Fourier transforms at the
same origin. The volume comparison first averages the fine field
over blocks of 4³ cells. Relative change is the norm of the complex
coefficient difference divided by the fine-field norm in the band.
Mode limits exclude the upper endpoint.

| Mode | Wavelength (Mpc/h) | RMS ratio, phase | Cosine, phase | Relative change, phase | Relative change, volume |
|---|---:|---:|---:|---:|---:|
| 4–8 | 12.5–25 | 1.0005 | 0.9980 | 6.32% | 6.39% |
| 8–16 | 6.25–12.5 | 0.9967 | 0.9763 | 21.72% | 22.30% |
| 16–32 | 3.125–6.25 | 1.0166 | 0.8283 | 59.11% | 59.12% |

Similar RMS amplitudes can conceal differences in spatial structure.
The shortest band spans only two to four coarse cells per wavelength.
The 128³ run is needed to measure how these discrepancies change
under successive refinements. No error relative to a continuum
solution follows from this pair. The [time refinement](../peak_growth_time_1779586/)
used the full original input spectrum and cannot bound the time error
for this reversed long-only test.
