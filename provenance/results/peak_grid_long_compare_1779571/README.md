# Density growth across three QUMOND meshes

Grammar 1779571 compared the same 250 reversed long-wave modes in
a 100 comoving Mpc/h box at a = 0.020007157295234 after 621 steps.
For each mesh the field is the final density contrast minus its initial
value. The table reports the Fourier norm of the difference relative to
the finer field after aligning cell centres. Bands exclude the upper mode.

| Mode | Wavelength (Mpc/h) | 64³ to 128³ | 128³ to 256³ | RMS ratio 128³/256³ |
|---|---:|---:|---:|---:|
| 4–8 | 12.5–25 | 5.00% | 1.33% | 1.00066 |
| 8–16 | 6.25–12.5 | 16.83% | 5.16% | 1.00109 |
| 16–32 | 3.125–6.25 | 48.24% | 16.44% | 0.98858 |
| 32–64 | 1.5625–3.125 | outside common range | 47.65% | 1.00336 |

Averaging 256³ cells into 128³ volumes instead gives 1.36%, 5.27%,
16.45% and 39.52%. All three common bands improve with refinement.
RMS amplitudes alone obscure substantial spatial differences. These
tests do not establish a continuum error bound or galaxy-scale force
convergence. Use the longest bands for cross-grid spatial comparisons.

[Run 1779569](../peak_grid_long_1779569/) added the 128³ mesh.
[Energy audit 1779604](../peak_parent_energy_1779604/) found a final
minimum specific thermal energy of 0.13657 km²/s². This endpoint does
not exclude earlier transient negative states. The HDF5 file and rank
logs remain in /gpfs/kjhan/RAR_QUMOND/runs/peak_grid_long_1779569.
Verify the local metadata with sha256sum --ignore-missing -c artifacts.sha256.
