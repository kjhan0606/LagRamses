# G451 initial phases in the linear BIMOND calculation

The [G451 zoom pair](../g451_l13_ic_pair_1912083/) uses the same MUSIC
white-noise realization in ΛCDM and QUMOND. We use the periodic base
grid from that realization to test the comoving phases in a third
calculation. The two dust sectors have the same mass density on a
common expanding background. The test excludes radiation, vacuum
energy, nonlinear evolution, refinement and gas dynamics. It does
not specify primordial BIMOND perturbations.

## Phase and amplitude conventions

The [reader](../../../tests/bimond/music_modes.py) uses XYZ order for
the 256 cubed cache. It selects the 1,054 independent conjugate pairs
with integer wave vectors of length 0 < |m| ≤ 8. The shortest wavelength
is 3.125 comoving Mpc/h. We use the shifted coordinates of the zoom.
The parent coordinate of its lower corner is (110, −98, −56) base
cells. The generator already applied the shift. We subtract the phase
of half a base cell in each direction when converting the discrete
transform to a continuous harmonic. The native solver then applies the
cell and face windows on its 32 cubed grid.

Each Fourier coefficient uses a forward transform divided by the
number of samples. A real harmonic has twice its modulus. Each shell
requires a four-component transfer row for the mean potential, mean
momentum, relative count and relative momentum. This convention
preserves the sign of the transfer. The [independent axis check](../../../tests/bimond/verify_music_modes.py)
uses the unfiltered MUSIC [plane sums](../g451_music_longwaves_1918895/full/ic_deltab_axis.tsv).
It fits one signed real gain across the three axes per wave number.
Only this uniform control enters the comparison of phases. The nested
zoom fields include contributions from finer levels.

## Growth on the shared matter background

The calculation covers the G451 interval from redshift 99 to the
[first planned output](../g451_l13_first_pair_1915476_1915477/).
We use the box length 25/0.6736 Mpc and the density coefficient
3 (67.36/299792.458)² × 0.0493017 per sector, in inverse square Mpc.
The regular relative solution grows as sinh(x)/x with x = 2k/(aH).
A forward extrapolation of a fixed initial amplitude can exceed the
linear domain. To compare implementations at finite precision, we
set the final response per unit white noise to 10⁻¹⁴ in each of two
separate tests. One excites only common count, the other only the
relative perturbation in the initial state. lagCAMB determines their
initial amplitudes by evolving the regular solution backwards. The
native solver integrates forwards. This construction tests transfer
and growth and cannot predict the amplitude in either sector.

The [synthetic fixture](fixture.py) uses three fundamental modes of
an 8 cubed noise grid. Exchanging x and z in its comparison table
increased the residual from 1.81 × 10⁻¹⁶ to 0.281. Doubling the
number of steps from 2048 to 4096 reduced the maximum relative
mode error from 2.43 × 10⁻⁷ to 1.54 × 10⁻⁸. The [fixture results](fixture.json)
and [three small tests](tests.txt) use generated samples only.

## Grammar submission

[Job 1920970](registration.txt) waits for [1920752](../bimond_chart_fft_1920752/).
The scheduler test used identifier 1920969. We verified the stored
[script](../../../tests/bimond/music_modes.sbatch) against lagRamses
`26ccaa5c452cf89e2fad4b3584e01942cb45935f`. It reads lagCAMB
`8e56d4aeeb3d81ea3cdcc10e115ed8f3f8c1f23e` and requests one CPU
and 4 GiB for up to ten minutes. The job saves compact mode tables
and no snapshots or backups. Results for the actual G451 phases
are pending. Neither G451 production run depends on this job.

## Native particle input

The [particle exporter](../../../tests/bimond/music_particle_input.py)
projects the saved endpoint amplitudes at the same scale factor. It
combines the common and relative responses, reconstructs the
longitudinal displacements and drifts on the two periodic vertex
lattices, and writes 32,768 particles per sector. The ASCII rows use
the unit-box origin and the native ordinary and twin tags, 1 and 30.
The exporter scales the peak count contrast to 10⁻⁴ for the input check.
The saved phase and transfer data carry their original time and length
coordinates.

The Fortran FFT test used 1,054 synthetic Fourier components. The
finite CIC density error was 3.21 × 10⁻⁵ of the test peak in each
sector. The HDF5 verifier recovered the shuffled synthetic positions
and velocities exactly, and rejected an invalid tag and an output
labelled after a kick.

Grammar job 1921361 waits for successful completion of 1920970. It passes the exported
G451 records to the native binary from the [two-sector restart
test](../bimond_rational_restart_1764161/README.md). The initial
HDF5 output is scheduled at a=1 in a non-expanding unit box and is checked
against the exported positions, velocities, masses and tags by
particle ID. The job requests one CPU, 4 GiB and six minutes. It plans
one initial snapshot capped at 32 MiB and zero backups. The stored
script matched the [source](../../../tests/bimond/music_particle_reader.sbatch).
The submission receipt is in
`/gpfs/kjhan/RAR_QUMOND/analysis/bimond_g451_reader_submission_NWSt8EX4`.
