# Which wavelengths set the initial gas angular momentum in the 25 cMpc/h zooms?

At z = 99 the first four Fourier shells reproduce the QUMOND input
velocities throughout the three traced regions. The same shells give
large residuals in ΛCDM. All regions share one periodic realization.

| Group | Q velocity error | Q angular momentum error | Q direction error | ΛCDM velocity error | ΛCDM angular momentum error |
| --- | ---: | ---: | ---: | ---: | ---: |
| 434 | 0.0111% | 0.1993% | 0.111° | 148.7% | 771.5% |
| 451 | 0.0610% | 0.0714% | 0.041° | 104.7% | 192.0% |
| 470 | 0.0649% | 0.0666% | 0.037° | 92.7% | 131.7% |

Here Q denotes the input to the baryon-only QUMOND calculation. Each
entry uses all traced cells without the buffer. We sum modes with
0 < |n|² ≤ 4, or wavelengths of 12.5 to 25 comoving Mpc/h. The velocity
error is the mass weighted rms of the vector residual after removing the
bulk velocity, divided by the rms speed about the measured bulk flow.
The angular momentum error is the norm of the vector difference divided
by the measured specific angular momentum. Partial waves can cancel in a
subvolume. Errors above 100% are possible and do not measure a fraction of power.

## Method and checks

Grammar job 1805258 completed in 58 seconds using revision 722f5c240.
We transformed the actual level-8 white noise in each translated frame
and checked the phases in the original frame across all three targets.
For k = 2πn/L the Fourier velocity is

    v(k) = i k / |k|² × F × T_vb(|k|) × W(n) × sqrt[p (2π/L)³ |k|^ns].

W is the FFT of the white noise divided by the square root of the cell
count. T_vb is column 12 of the signed CAMB tables. We used the logged
lagMUSIC values of F and p. We evaluated the series at the actual
centres of all 4096 level-12 cells per traced parent. An oblique test
wave checks the phase and axis order. Both the synthesis and the
measurement use the same level-12 gas masses. The code reproduces the
[previous vectors and rms speeds](../zoom_inner_spin_1805225/) for
all selections. No velocity amplitude, position or direction was fitted.

The [reference normalization](../peak_reference_ic_1781020/normalization.json)
at As = 2.1 × 10⁻⁹ would increase the transfer amplitudes by a common
factor of 1.01932 at fixed tables. The additional aH/h correction
for ΛCDM changes F from 561.24855 to 569.40428 km/s per Mpc/h,
giving a combined velocity factor of 1.03413. For Q, F is already
241.91568 km/s per Mpc/h. These changes are too small to account for
the measured velocity contrast. The zoom files remain unchanged.

[All six cutoffs and eight selections per target](waves.csv) include
the upper limit on |n|², velocity in km/s, specific angular momentum in
proper kpc km/s and angles in degrees. The residuals depend on the
finite domain and on how lagMUSIC builds nested fields. The result
concerns the prescribed GR initial conditions before evolution. It
does not establish convergence with box size, verify the nonlinear
force solver or identify a formed galaxy.
