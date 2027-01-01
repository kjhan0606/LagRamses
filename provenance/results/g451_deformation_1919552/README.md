# Is the gas around G451 contracting or rotating?

Grammar [job 1919552](accounting.psv) measured the three-dimensional
gas velocity gradient at 6,729,600 centres on a common level-12 mesh.
At redshift 48.982 the two models give positive separation rates along
all three principal axes at every sampled position. The QUMOND snapshot
at redshift 39 gives the same sign. None of these outputs contains a
star or a black hole. The data cover the selected region of one zoom.
They cannot exclude collapse on smaller scales or elsewhere in the box.

## Separation and rotation

We use centred differences at offsets of one, two and four cells.
The proper velocity gradient in units of the Hubble rate is
`A = I + grad(v_pec)/H` in proper coordinates. The minimum in the
table is the smallest eigenvalue of the symmetric part of A across
all sampled positions. The trace of A measures the local volume
expansion in units of H. Homogeneous expansion gives 1 and 3 for
these two measurements. The last two columns give the gas-mass-weighted
rms of half the magnitude of the curl in units of H and of the
Frobenius norm of the traceless symmetric part of A. Both remove
isotropic expansion. Uniform translation cancels from all derivatives.

| Redshift | Model | Offset | Minimum rate | Minimum trace | rms spin / H | rms shear / H |
|---:|---|---:|---:|---:|---:|---:|
| 48.982 | ΛCDM | 1 | 0.210408 | 1.48166 | 0.004162 | 0.15505 |
| 48.982 | ΛCDM | 2 | 0.319425 | 1.68639 | 0.004601 | 0.14992 |
| 48.982 | ΛCDM | 4 | 0.448683 | 1.84112 | 0.007838 | 0.14028 |
| 48.982 | QUMOND | 1 | 0.995076 | 3.01433 | 4.50 × 10⁻⁹ | 0.01154 |
| 48.982 | QUMOND | 2 | 0.995076 | 3.01433 | 8.85 × 10⁻⁹ | 0.01154 |
| 48.982 | QUMOND | 4 | 0.995076 | 3.01433 | 3.91 × 10⁻⁸ | 0.01154 |
| 39 | QUMOND | 1 | 0.989351 | 3.02977 | 2.67 × 10⁻⁸ | 0.02555 |
| 39 | QUMOND | 2 | 0.989351 | 3.02977 | 3.70 × 10⁻⁸ | 0.02555 |
| 39 | QUMOND | 4 | 0.989351 | 3.02978 | 1.16 × 10⁻⁷ | 0.02555 |

At redshift 39 in QUMOND, the volume expands faster than the background
at every sampled centre even though some individual directions expand
more slowly. This agrees with the [outward velocities at the gas peaks](../g451_z39_radial_flow_1913386/).
In ΛCDM at redshift 48.982 the minimum volume expansion rate is already
below the background rate. The minima for the two models need not occur
at the same position. The initial perturbations and Hubble rates differ,
so this comparison cannot isolate a change in the gravity law.

The curl depends on the differencing interval. A centred difference
can even yield a nonzero curl for a sampled potential flow. We have
no convergence measurement for the tiny values in QUMOND. Local spin
alone cannot establish rotational support or a rotation curve.

## Reproduction and next pair

The [analysis](../../tools/g451_deformation.py) reproduces the
[earlier paired rates](../g451_strain_1892997/) at all three offsets and
passes [affine velocity tests](diagnostics.txt). The [measurements](rates.json)
include the Hubble rates, cell widths, populations and coverage.
The analysis adopts the same 2,014 eligible parents, mesh convention
and complete stencils as the [original series](../g451_strain_1892871/).
The redshift 39 result currently uses only QUMOND coverage.
The two analyses use independent masks even when the counts agree.

[Job 1919561](z39/job.psv) waits for the [32-rank ΛCDM repeat](../g451_llf32_restart_1913181/).
It will compare the accepted pair at redshift 39 with a common mask.
We checked the stored script against this archive. These jobs only read
simulation outputs and produce compact statistics. The scheduler arguments
are in [args.txt](args.txt) and [z39/args.txt](z39/args.txt). Verify the
compact records with `sha256sum --strict -c local.sha256`. The input and
source manifests refer to the original allocation on Grammar.
