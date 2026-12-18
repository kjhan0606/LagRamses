# Moving the finest AMR boundary through an oblate disc

Grammar 1775586 repeats the [wide disc calculation](../peak_disc_force_1775299/)
with the last refinement restricted to |x| < 2 sigma (2.265 kpc).
The parent levels, mass integrals, scale heights and GMRES(200)
test solver are unchanged. The 1.77 and 2.18 kpc rings lie inside
the boundary. The 2.57 kpc ring crosses it. At each resolution we
average the two planes adjacent to z = 0 locally. We interpolate
first within each y column, then across unequal x spacings. The wide
reference reproduces all 18 archived speeds for both fields at 128
angles. The comparison uses 2048 angles per ring.

The contrast is log10 of mean inward acceleration at 2.18 kpc minus
the interpolation in log radius between the other two rings. Shifts
compare the restricted mesh with the wide block at the same maximum
level. The sampling column subtracts the shift at 1024 angles.
The force in both runs comes from the compiled single-rank fixed
epoch solver. The experiment does not test MPI boundaries, evolution,
a cosmological halo or the production GMRES restart length.

| Level | Newtonian shift (dex) | QUMOND shift (dex) |
|---|---:|---:|
| 19 | 0.0044221 | 0.0041879 |
| 20 | 0.0018914 | 0.0017355 |
| 21 | 0.0003412 | 0.0002864 |

All six relative residuals are below 1e-9. Angular sampling changes
the shift by less than 3.2e-7 dex. At L21 the outer QUMOND speed
falls from 159.933 to 159.820 km/s. The largest individual change
around that ring is 0.371 per cent, compared with 0.0704 per cent
for the ring speed. The smooth disc does not bound the effect on
a clumpy gas map. The manifest of inputs refers to the Grammar run
directory under /gpfs/kjhan/RAR_QUMOND/analysis.
