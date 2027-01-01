# Two BIMOND matter sectors on a periodic mesh

The [Fortran interface](../../../patch/lagRamses/bimond_chart_fft.f90)
takes real scalar waves with signed integer wavevectors and phases
in radians. It uses the [shared flat dust equations](../bimond_native_mode_1920194/)
for a common time interval. The caller supplies a mean lapse, a mean
momentum, a relative coordinate count and a relative momentum for each
wave. A zero interval projects the initial conditions. Advancing a
second interval uses the saved four amplitudes of each wave, including
relative momentum at zero mobility.

## Grid convention

The input state has Fortran shape (4, nm). The output has shape
(10, 2, n, n, n), with x varying fastest among spatial indices.
For C arrays the corresponding shapes are (nm, 4) and
(n, n, n, 2, 10) in z, y, x order. Each sector receives a cell
count contrast and the x, y and z upper face averages of longitudinal
displacement, drift and acceleration. The [direct projection](../../../tests/bimond/chart_cells.md)
defines the spatial windows. The FFT changes the cost of field synthesis
from a product of cell and mode counts to a sum of mode work and
twenty real transforms. The integration still advances each wave
separately.

For a real wave the code splits its amplitude equally between the two
conjugate frequencies. The transform stores nonnegative x frequencies,
so only modes on the x = 0 plane require both entries. Repeated entries
add, including sine and cosine quadratures of the same wave. The zero
mode and unresolved or Nyquist components are rejected. A failed call
leaves both destination arrays unchanged. The grid interface returns
status 1 for bad input, 2 for a constraint pole, 3 for numerical failure,
4 for insufficient time resolution and 5 for allocation or FFT planning
failure. The projection alone uses 2 for workspace failure.

## Checks and limitations

Packing the two sectors into one complex inverse transform caused
roundoff from a large ordinary perturbation to contaminate the twin
field. The synthetic test with a twin amplitude ratio of 1e-15 failed
with a maximum absolute difference of 1.52e-15. Independent real
inverse transforms pass the same test and preserve an exactly empty
sector. The [five small tests](tests.log) also check odd and even grids,
signed modes, nonzero phases, flux divergence, restriction, sequential
updates and rejection without partial updates.

The [4 cubed fixture](fixture.json) evolves 26 real components over
64 steps from a = 0.25 to 0.265. It uses lagCAMB's regular solution
for pressureless matter with zero vacuum density. Each component
uses a random test coefficient with seed 451. The [comparison](../../../tests/bimond/verify_chart_fft.py)
evaluates the endpoint drift and differentiates it to obtain the
acceleration. The native FFT fields are checked against the direct
sum at 23 sampled indices, which may repeat. Each reported component
error divides the maximum absolute difference by the maximum absolute
reference for that component and sector. The divergence test covers
the entire mesh.

Grammar [job 1920752](registration.txt) waits for the lagCAMB regular
solution check 1920095 and the lagRamses single-mode check 1920194.
It requests one CPU and 2 GiB for up to eight minutes. It tests
3,374 and 29,790 real components on grids of 16 and 32 cells per side.
The script stored by Slurm matches [the submitted script](../../../tests/bimond/chart_fft.sbatch).
It uses lagRamses fa1eb88cf90a1540bf68f5de45f23fe4bbd9186d and
lagCAMB 8e56d4aeeb3d81ea3cdcc10e115ed8f3f8c1f23e. No snapshots or backups
are requested. ID 1920751 belongs to the scheduler test only.

The synthetic coefficients have no primordial normalization and do
not use the G451 noise realization. This module has no radiation,
nonlinear force closure, adaptive mesh update or gas feedback.
The tests address the linear mapping and implementation. They cannot
establish physical stability or a galaxy formation prediction.
