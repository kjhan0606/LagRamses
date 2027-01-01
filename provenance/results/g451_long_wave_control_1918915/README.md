# G451 initial short-wave control

The [Astra review](../../reviews/astra63_g451_20261230/) proposed
a QUMOND zoom pair to test whether short initial waves affect the
first persistent gas concentration. The control starts from the
registered G451 L13 baryon-only realization. It shares the saved
phase files, the extended CAMB table, expansion and normalization.
We zero Fourier transfers at wavelengths shorter than
3.125 comoving Mpc/h, or wave numbers larger than
\(2.0106193\,h\,\mathrm{Mpc}^{-1}\). The cutoff is inclusive at
integer box radius eight and applies to the density and velocity
transfers before MUSIC constructs the initial fields.

## Uniform grid

The first wrapper, 1918856, stopped while checking the log of its
successful baseline calculation. Run 1918871 then generated all
three 256³ gas initial conditions. With the cutoff disabled, the
modified MUSIC binary reproduced all four archived GRAFIC fields
byte for byte. With the cutoff enabled, the maximum relative
complex error across retained modes was \(4.70\times10^{-10}\).
The fraction of original stopband power left in the output was
\(2.66\times10^{-7}\) for density and at most \(5.15\times10^{-5}\)
for the velocity components. See the [comparison](float32-comparison.json).

The run stopped at the cutoff-mode tolerance. The relative
errors in the two weakest boundary velocity measurements were
\(3.52\times10^{-4}\) and \(3.26\times10^{-4}\) after GRAFIC
rounded the fields to float32. Job 1918895 measures these modes
from the axial plane sums before that conversion. The two
modified sources have passed their [native compiler syntax
check](uniform-axis-syntax.txt). The job was pending when we
registered the zoom.

## Actual zoom

Grammar job 1918915 depends on 1918895 and both first-output
writers, 1915476 and 1915477. It uses one task, eight CPUs,
256 GiB of memory and a two-hour limit. It has positive Slurm
niceness so the main zooms have priority. See the [scheduler
receipt](zoom-scheduler.txt) and its [batch script](../../tools/g451_music_longwaves_zoom.sbatch).

The job writes one GRAFIC hierarchy, about 16.66 GiB at the
measured dimensions, and a level-12 view that shares the
underlying fields. It compares the realized geometry with the
full-spectrum run. It also evaluates the low modes from the
coarse mesh at the physical centres of sampled fine cells.
These measurements check how refinement and interpolation
change the prescribed spectrum before either control evolves.
