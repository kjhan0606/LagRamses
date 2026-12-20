# Radial gravity in the pilot zoom at two spatial resolutions

## Question and sample

How much does the predicted inward acceleration change when we
double the spatial resolution? Can a change in the slope of the
force be measured as reliably as the mean force? We use the
[original pilot](results/peak_shell_resolution_1790617/) with
shared initial modes through level 13. Level 14 adds shorter waves.
The pilot has a different primordial normalization from the calibrated
production series. The results test sensitivity to the combined change
of initial conditions and numerical resolution.

We use the same 343 centres as the [fixed-radius measurements](results/peak_fixed_pc_1778776/).
All positions belong to a single zoom. They are correlated. At each
centre we use three circles in the xy, yz and zx planes. No inclination
or centre was chosen to maximize rotation. The radii are 365, 729,
1458 and 2916 physical pc. We do not require inward force at every
position. Neither epoch contains a resolved galaxy with a measured
rotation curve.

## Measurement

[The code](tools/peak_ring_mesh.py) interpolates the stored acceleration
on 512 azimuths and takes the mean of its component towards the
centre of the circle. Write this mean as A(R). It also measures the
two coefficients of the second Fourier harmonic. For two successive
radii we measure

D = A(R₂) − (R₂/R₁) A(R₁).

Uniform acceleration cancels around a circle. A linear gradient
contributes to A in proportion to R and cancels from D. We tested
these identities on a translated field with unequal principal rates
and recovered its known quadrupole. D measures a departure from a
linear radial profile. It does not compare two independent data points.

For every quantity Y we compare the full arrays over centres and
planes. The error metric is ‖Y₁₃ − Y₁₄‖₂ / ‖Y₁₄‖₂. It does not
divide by individual values that can pass through zero. We also
average the eight fine accelerations in each coarse cell and repeat
the angular sampling. Comparing this field with the original fine
field holds the evolution fixed and measures the effect of changing
the sampling. The two changes are correlated and their norms need
not add.

The QUMOND and Newtonian gas runs share initial baryon fields and
a background. Their difference includes the response of the gas to
gravity. The ΛCDM runs have their own initial conditions and CDM.
In both ΛCDM resolutions the output precedes the final FFT solve.
The logs bracket the first output between steps 8 and 9 and the
second between steps 62 and 63. We use the stored fields at the
same stage of the integration across resolutions. We do not use
the QUMOND minus ΛCDM arrays for a simultaneous gravity comparison.

## Differences between the two meshes

[Grammar 1797908](results/peak_ring_mesh_1797908/summary.json) read
the six pilot outputs at a = 0.01007596 and [1797909](results/peak_ring_mesh_1797909/summary.json)
read the six at a = 0.01169988. These correspond to steps 8 and 160
of the QUMOND evolution. The fine cell widths were 91.13 and
105.82 pc. The coarse widths were twice as large. The 365 pc radius
therefore spans only 2.00 and 1.72 coarse cells. Each input passed the
archived checks on the volume averages of local force differences.

| Step | Model | A at 365 pc | A at 729 pc | A at 1458 pc | A at 2916 pc | D for 365–729 pc | D for 729–1458 pc | D for 1458–2916 pc |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 8 | QUMOND | 0.0218% | 0.0218% | 0.0218% | 0.0219% | 4.10% | 2.78% | 1.59% |
| 8 | Newtonian gas | 0.0231% | 0.0231% | 0.0231% | 0.0232% | 2.81% | 1.72% | 1.32% |
| 8 | ΛCDM | 8.43% | 4.01% | 1.66% | 0.62% | 26.93% | 13.32% | 5.54% |
| 160 | QUMOND | 0.0140% | 0.0140% | 0.0140% | 0.0141% | 25.82% | 6.12% | 2.75% |
| 160 | Newtonian gas | 0.0174% | 0.0174% | 0.0174% | 0.0174% | 35.82% | 8.31% | 2.18% |
| 160 | ΛCDM | 9.90% | 4.85% | 1.93% | 0.73% | 32.36% | 16.07% | 6.52% |

At step 160 the innermost QUMOND difference D has an rms amplitude
of 3.94 × 10⁻²⁰ m s⁻². The rms of A at 729 pc is 1.57 × 10⁻¹⁴ m s⁻².
Their ratio is about 2.5 parts per million. Thus a large fractional
shift in D can coexist with close agreement in A. Averaging the fine
forces over octets alone changes the innermost D by 5.85% in QUMOND
and 17.70% in ΛCDM. Halving the angular sampling changes D by less
than 0.011% in both models across all radii and both epochs.

## Stability of the sign over three radii

[Grammar 1797920](results/peak_ring_curvature_1797920/summary.json)
measured the difference between the middle A and the straight line
through the other two values as a function of radius. This removes
any constant offset and linear trend, including a uniform tidal
gradient. It is defined for both inward and outward accelerations.
The [analysis](tools/peak_ring_curvature.py) also computed the difference
from the two slopes and checked both expressions against each other.

For each triple we give the rms residual divided by the rms middle
acceleration, the relative change of the residual from one mesh
to the other, and the number of sign changes among 1029 combinations
of position and plane. The inner triple spans 365–1458 pc and the
outer triple 729–2916 pc.

| Step | Model | Triple | Residual / middle | Mesh change | Sign changes |
|---:|---|---|---:|---:|---:|
| 8 | QUMOND | Inner | 8.57 × 10⁻⁶ | 2.91% | 0 |
| 8 | QUMOND | Outer | 3.43 × 10⁻⁵ | 1.56% | 0 |
| 8 | ΛCDM | Inner | 0.182 | 22.16% | 62 |
| 8 | ΛCDM | Outer | 0.202 | 10.34% | 26 |
| 160 | QUMOND | Inner | 5.84 × 10⁻⁶ | 6.80% | 0 |
| 160 | QUMOND | Outer | 2.34 × 10⁻⁵ | 2.69% | 0 |
| 160 | Newtonian gas | Inner | 6.70 × 10⁻⁶ | 10.88% | 32 |
| 160 | Newtonian gas | Outer | 2.65 × 10⁻⁵ | 2.79% | 0 |
| 160 | ΛCDM | Inner | 0.186 | 26.19% | 84 |
| 160 | ΛCDM | Outer | 0.204 | 12.38% | 43 |

The inner QUMOND residual has rms amplitude 9.16 × 10⁻²⁰ m s⁻² at
step 160. Its sign is stable across these two meshes even though the
signal is very small. The inner ΛCDM residual changes sign at 84
positions and orientations. Sampling the same fine ΛCDM field on
the coarser grid changes the residual by 14.25%. This is substantial
compared with the full mesh change of 26.19%. The pilot cannot
separate all contributions from particle sampling, shorter initial
waves and mesh errors.

For the later galaxy comparison, test the sign and amplitude of
the same radial statistic at the observed radii on successive meshes.
A small error in the mean force alone gives no guarantee about that
statistic. Neither the 365 pc nor the 729 pc result sets a universal
resolution cut for a disc. These data precede disc formation.

### Reproducing the measurements

Each archive contains the input hashes and the batch script. In
rings.npz the arrays q, n and l have axes for mesh (native L13,
octet-averaged L14, native L14), azimuth count (512, 256), radius,
plane, position and coefficient (mean, cosine and sine at m = 2).
The positions are offsets from the pilot vertex (8224, 8224, 8224)
in L14 cells. Each archive also includes the radii in pc. The
acceleration coefficients have units of m s⁻².
