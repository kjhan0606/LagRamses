# Native QUMOND field and the local algebraic estimate

Grammar 1777982 and 1778007 read the same-epoch QUMOND and baryon-only
Newtonian snapshots from jobs 1776625 and 1777551. The executable, input
fields, time steps and baryon-only background match. The two gas fields
evolve separately. The [aperture audit](../peak_force_control_diagnostic_1777950/README.md)
measured a small difference in their background-subtracted gas excess,
but that is not a bound on every cell or every Fourier mode.

For every common L14 leaf, compute the local estimate

    g_alg = nu(|g_N| / a0) g_N,
    nu(y) = (1 + sqrt(1 + 4/y)) / 2,
    a0 = 1.2e-10 m s^-2.

Compare g_alg with the native QUMOND field g_Q in physical units. A
synthetic field verifies the local formula. The direct simulations have
zero prescribed external acceleration and a phenomenological background.
The diagnostic is not a QUMOND field solve.

| Common sample | Cells | L2 difference / QUMOND L2 | After subtracting separate sample means |
| --- | ---: | ---: | ---: |
| All tagged L14 | 30,114,000 | 0.04461 | 0.21213 |
| At least 2 interior steps | 29,203,607 | 0.04460 | 0.21214 |
| At least 5 interior steps | 28,070,328 | 0.04459 | 0.21215 |

The percentage is the vector norm of g_Q − g_alg divided by the norm
of g_Q over the same cells. For the last sample, subtracting the mean
of each vector field gives an RMS QUMOND fluctuation of 4.88e-13 m/s².
The comparison after mean subtraction describes spatial variation and
uses the acceleration fields as solved before subtraction. Mean removal
is a diagnostic; it does not change the fields or rerun QUMOND.

Job 1778007 evaluated the centred moments both through accumulated raw
moments and directly from residual vectors in a second pass. The two
methods agreed to relative tolerance 1e-8. The matching input digests,
namelist comparison, numerical checks and field tables are archived.

The absolute vectors include large-scale fields, while a common constant
vector is removed from the spatial-variation comparison. The mismatch can
include genuine nonlocal QUMOND effects, different evolved gas fields,
and numerical errors. The calculation cannot assign the full mismatch to
any one cause or establish force convergence. It covers a single early
region at z ≈ 98.25, not an evolved galaxy or an observed RAR. The
baryon-only initial spectrum is not a derived relativistic MOND model.
