# Sensitivity of baryon-only GR initial fields

## Parent grid at z = 49

Grammar 1757359 ran the [four CAMB 1.6.5 settings](parent/comparison.json)
at revision de85b4ee. All use the same baryon-only GR cosmology with Λ.
The k sampling changes the guard wavenumber used to initialize the
thermal background. The adjusted coarse table compensates for that
effect by shifting its requested maximum k. At matched thermal start
the 1,109 shared nodes in [16,32) and 887 in [32,55.72) h/Mpc agree
exactly at output precision under doubled k sampling. At fixed sampling
the change of the initialization setting gives RMS differences of
11.23% and 21.83% for density and 11.30% and 21.99% for velocity
convergence. Increasing the integration tolerance boost from 1 to 1.2
at fixed sampling and thermal start changes those upper-band values
by less than 0.044% of the reference norms.

The [first stage](lattice/baseline.sha256) of Grammar 1758503 at
1c55cfa6 measures a separate effect. It evaluates signed spline
interpolants on the same 256³ periodic grid in 25 Mpc/h. The
[calculation](../../tools/qumond_parent_background.py) uses the exact
multiplicity of each integer shell, excluding the zero mode. It
weights density by k^0.965 and peculiar velocity by k^(0.965−2)
in the variance sums, since aH/k converts convergence into velocity
and the background is fixed. The reported residual is the norm of the
difference divided by the reference norm. Summing across bands
reproduces the single-bin result. This is expected variance for common
primordial phases, before windowing. A particular random realization
can differ.

| Change | Density, all | Speed, all | Density, 16–32 h/Mpc | Speed, 16–32 h/Mpc |
|---|---:|---:|---:|---:|
| Thermal start | 2.68 × 10⁻⁶ | 1.44 × 10⁻⁶ | 12.38% | 11.58% |
| k sampling | 1.81 × 10⁻⁵ | 4.96 × 10⁻⁷ | 85.29% | 98.58% |
| Integration tolerance | 3.20 × 10⁻⁹ | 1.01 × 10⁻⁸ | 0.0144% | 0.0123% |

The [full table](lattice/parent_1.csv) includes the 1,418 modes in
the [short AMR tests](../paired_mesh_1758466/README.md). They account
for more than 99.999999% of the reference density variance in this
box. The large off-node interpolation differences in individually
weak bands are compatible with a small integrated residual. This
limits claims about high-k seeds based solely on common-node or
total-variance agreement. The parent result cannot certify an
L12 zoom. Two pairs with background time sampling factors 2 and 4
are separate, pending calculations. This archive contains only the
sealed first stage of 1758503.

## Zoom grid at z = 99

Grammar 1757420 completed both [coarse](z99/coarse_fixed/settings.json)
and [fine](z99/fine/settings.json) tables at the original tolerance.
All five coarse modes chosen in the [tight-coupling test](../qumond_tc_1757398/README.md)
match exactly. The tighter integration [failed](z99/fine_tighter.log)
at the initial scalar step, before the tight-coupling switch. For
index 4978 the starting time is 1.564 × 10⁻⁶ Mpc and the default
minimum step is 2.060 × 10⁻⁶ Mpc.

Grammar 1758394 changed only the initial transfer step minimum relative
to the earlier restart treatment. Its two sparse integrations finished.
The subsequent check selected the wrong adjacent indices for the
level 12 Fourier corner and stopped. Grammar 1758428 verified both
sparse records, corrected the bracket to 4945 and 4946 on the complete
fine k grid, and resumed with the full transfer loop. Both initial
minima, 10⁻⁹ and 10⁻¹⁰ Mpc, give identical [seven-mode values](step_check/sparse.txt)
at fixed error tolerance. The full tighter table and any z = 99
convergence claim remain outstanding. The two completed tables,
failed logs and step checks are preserved. No GRAFIC files were
released from these diagnostics.

The archived hashes refer to the originals under
`/gpfs/kjhan/RAR_QUMOND/analysis`. [Local archive hashes](archive.sha256).
