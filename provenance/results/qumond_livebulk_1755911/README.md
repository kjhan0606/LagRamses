# Relative acceleration and accumulated stellar kicks at the QUMOND site

Grammar 1755911 used 1c73830. All force differences below use the
[aligned subcubes](../qumond_liveparts_1755882/README.md) and divide
by the RMS of the eight original-source 256³ acceleration vectors.
Bulk is the norm of the mean error. Differential is the RMS error
after removal of its mean. The squared terms recover the total
squared discrepancy. This normalization avoids dividing by a nearly
vanishing mean force.

| Third step, export 6 | Bulk | Differential | Total | Reference change from 128³ |
|---|---:|---:|---:|---:|
| Original L5 | 14.171% | 26.199% | 29.786% | 0.890% |
| Extended L5 | 0.029% | 12.497% | 12.497% | 0.889% |
| Nested L6 | 0.028% | 4.062% | 4.063% | 0.893% |

For nested L6 versus original L5 the differential change in uniform
reference fields from the evolved source at step three was 0.635%.
The corresponding change in the compiled-minus-reference residual
was 24.917%. At step eight they were 3.370% and 24.646%. These
vector contributions can cancel. The reference shift tests uniform
resolution and does not prove continuum convergence.

## Stellar gate at step three

We followed the same pre-existing stars selected in the [aperture audit](../qumond_aperture_1755558/README.md),
retaining their final membership and post-return masses. Start means
each star's first recorded pre-kick velocity in steps indexed 1 or 2,
converted at the evaluation epoch. We verified the sum of both half
kicks per step and velocity continuity for stars spanning both steps.
The dispersion of the accumulated velocity change bounds the change
in dispersion along each Cartesian axis.

In the common cube the highest component starts at 100.30, 100.46
and 101.37 km/s and ends at 100.80, 100.97 and 101.73 km/s. Across
the eight native L6 subcubes it starts at 10.36–10.87 and ends at
10.89–11.36 km/s. The largest component dispersion of the accumulated
kicks was below 1.44 km/s in each subcube. Thus the 20 km/s threshold
already separates the two aperture choices in the first recorded
velocities for this fixed selection. This diagnostic does not remove
gravity from the gas evolution, rerun stellar formation or vary the
other seed criteria. The imposed counterflow and the numerical force
errors preclude inference of a physical black hole birth epoch.

[Acceleration terms](rms.csv) · [Component dispersions](stars.csv)
