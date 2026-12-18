# Resolving stellar gravity at the pilot SPARC radial intervals

Grammar 1776956 used twice each shorter radial interval as a trial
wavelength. This assumes a sign reversal across one interval. The
intervals describe sampling and may be smaller than a telescope beam.
We tested 181 wave directions in the xy plane at z=0 in a 100 Mpc/h box.
The table gives the first level with at most 5% loss in the fundamental
of the force sampled by particles across the tested directions.

| Pilot | Interval (kpc) | One-cell cloud | Two-cell cloud | Two-cell side (pc) |
|---|---:|---:|---:|---:|
| NGC 2403 | 0.39 | 22 | 22 | 70.8 |
| NGC 7793 | 0.70 | 21 | 21 | 141.6 |
| DDO 154 | 1.97 | 19 | 20 | 283.2 |

For dimensionless wavevector k, assignment multiplies the fundamental by
D = product over axes of sinc(k_i/2) sinc(b k_i/2), with sinc(x)=sin(x)/x
and cloud side b cells. Interpolation contributes a second D. The centred
gradient projected onto k and the seven-point Laplacian contribute
sum(k_i sin k_i) / sum(4 sin²(k_i/2)). Direct overlap sums and periodic
FFT solves along x agree within 6.5e-6 in absolute response.

Keeping the original 2^-13 box side even at infinite grid resolution
would transmit at most 0.92%, 0.43% and 6.59% of the stellar source
amplitude in these trials. The original z=99 test had no stars or sinks.
The 5% budget is exploratory. Gas, nonlinear QUMOND, finite particle
noise, AMR interfaces and actual rotation curves require separate tests.
For a two-cell cloud at level L every overlapping leaf must reach L-1.
The particle and sink widths stay fixed once initialized.
