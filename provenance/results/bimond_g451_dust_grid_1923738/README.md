# A linear test of the ordinary and twin matter fields

We isolate the limit in which both sectors share a flat background
with pressureless matter and zero vacuum energy. This permits an
independent check of the [time integrator](../bimond_g451_matter_1923646/)
and its projection onto the mesh. With x = 2k/(aH), the difference D
in the two count contrasts obeys (xD)″ = xD, where primes denote
derivatives with respect to x. The [analytic update](../../../patch/lagRamses/bimond_shared.f90)
carries the relative solution separately. It cancels the decaying
term before dividing by x² at long wavelengths. The [mesh routine](../../../patch/lagRamses/bimond_chart_fft.f90)
then constructs the count contrast, displacement, drift and acceleration
in each sector.

All [24 unit tests](unit.txt) passed. In a separate [three-mode test](synthetic.json)
the maximum relative RMS difference across the 20 fields was 2.53 × 10⁻¹⁰.
The reference uses lagCAMB amplitudes at the final time. A direct sum
at 61 sites checks the Fourier projection, while splitting the evolution at
the geometric mean of the two scale factors checks the restart.

## G451 comparison on Grammar

[Job 1923738](job.sbatch) uses the G451 white noise at level 8 and selects
1,054 independent modes with integer wavevector length at most 8.
The [comparison](../../../tests/bimond/music_dust_grid.py) runs from
a = 0.01 to a = 0.011699877790578905 on a 32³ mesh. Both regular
solutions have a prescribed final count response of 10⁻¹⁴ per unit noise.
These amplitudes serve only to test the equations. They cannot establish
a primordial spectrum, the validity of nonlinear evolution on a refined
mesh or a galaxy rotation curve.

The [measured errors](comparison.json) are relative to lagCAMB at the
same scale factor. The maximum relative RMS over the full mesh was
1.36 × 10⁻¹⁰ in the ordinary sector and 2.39 × 10⁻¹³ in the twin sector.
The direct sum gave a maximum of 1.51 × 10⁻¹⁰. Dividing the evolution
into two intervals changed the output fields by at most 4.25 × 10⁻¹¹
in relative RMS. The six checks passed the specified 10⁻⁹ tolerance.
The [24 tests on Grammar](tests.txt) passed with the same compiled code.
No snapshot was written.

The regular relative mode is proportional to sinh(x)/x. The
[independent calculation](verified.txt) gives log₁₀ growth factors of
24.03 and 192.52 at the shortest and longest wavevector lengths.
The prescribed final amplitude therefore requires initial relative
responses of order 10⁻³⁸ to 10⁻²⁰⁷ per unit noise. Agreement at the
final time tests propagation of a separately stored relative amplitude.
It supplies no physical reason to select such small initial amplitudes.
A production initialization needs a physical spectrum and a treatment
of the nonlinear regime before extending the calculation to a zoom.

Run `sha256sum --strict -c artifacts.sha256` and
`python3 -IsB verify.py` here. The full compiler inputs and binary
checksums are available in
`/gpfs/kjhan/RAR_QUMOND/analysis/bimond_g451_dust_grid_1923738`.
