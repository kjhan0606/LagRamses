# Stellar birth and spatial resolution in the same dense box

Grammar 1791459 (38c74eed) compared the [original pair](../peak_birth_release_1791360/)
and the [lower threshold pair](../peak_birth_release_1791451/).
The two new namelists differ from their counterparts only in the
minimum level at which stars and sinks can form. We checked the initial
files, executable, output epoch, mass, mesh nesting, cloud widths, gas
thermal energy and force norms. The cloud side is one L6 cell in all runs.

| Minimum birth level | Finest occupied level | Stars | Stellar mass in box units | Final leaves | L6 leaves outside selection | L7 leaves outside selection |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 6 | 0 | 0 | 1205 | 0 of 64 | none |
| 7 | 7 | 69 | 0.00020956 | 4096 | 1068 of 1520 | 0 of 512 |
| 6 | 6 | 66 | 0.00020049 | 2913 | 416 of 744 | none |
| 6 | 7 | 69 | 0.00020956 | 4096 | 1068 of 1520 | 0 of 512 |

A leaf is outside the selection if its target tracer fraction is at most
0.5. The table counts the final locations only. It cannot distinguish
mesh buffers, transported gas and refinement around a moving source.
The tracer selects births and need not bound the entire mesh.

With L7 active, the two birth thresholds give identical endpoint
gas density, thermal energy and acceleration fields in this comparison.
All births occur on L7. With the birth level fixed at six, the L6 and
L7 runs differ in stellar mass by 4.33% of the L7 value. The L2 norm
of their acceleration difference is 10.50% of the L7 norm over the
box and 17.07% in the central cube of side one eighth of the box.
Averaging over L5 cells reduces these numbers to 1.62% and 1.87%.
The central thermal energy density differs by 51.11%. Occupancy,
spatial resolution, gas evolution and stochastic sampling can all
contribute. Similar star counts do not establish force convergence.

In [changes.csv](changes.csv) the right run supplies the denominator.
Each mesh is represented by its leaf averages on the common L7 lattice.
No interpolation creates finer information. These measurements apply
to a short synthetic test and cannot set the cosmological birth level.
Verify the compact archive with `sha256sum --strict -c artifacts.sha256`.
