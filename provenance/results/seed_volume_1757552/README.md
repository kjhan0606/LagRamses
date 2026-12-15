# Volume dependence of the initial acceleration at z = 49

Grammar 1757552, revision 2dc9103b. Starting with the archived white
noise and signed transfers, the three reconstructed Fourier vectors
agree with the [original realization](../paired_seed_1757515/README.md)
to within 3.11 × 10⁻¹⁰ in relative RMS. There are no new GRAFIC fields
or snapshots.

## Realization variation at fixed volume

Draw 64 independent Gaussian fields with PCG64 seed 20261216. Each
pair uses the same complex mode in both branches. Solve periodic
QUMOND on 32³ with no imposed external field for the 1,418 signed
input modes. The denominator is the linear ΛCDM total acceleration
RMS in each draw. Percentiles are empirical diagnostics of these
initial fields in 25 Mpc/h cubes.

| Gas input | Ratio p05 | Median | Ratio p95 | Median cosine with ΛCDM |
|---|---:|---:|---:|---:|
| Baryon-only GR | 0.06822 | 0.07982 | 0.08622 | 0.65988 |
| Gas from ΛCDM | 0.73022 | 0.79137 | 0.87577 | 0.99283 |

The largest absolute ratio change for the first eight draws on 64³
is 2.70 × 10⁻⁶ and 2.34 × 10⁻⁵ respectively. The second line uses
ΛCDM baryon modes as a control, with the CDM removed before the solve.

## Missing long waves

Hold k_max = 1.75929 h/Mpc fixed. Count integer modes exactly by
convolving the multiplicities of squared coordinates. For each box,
calculate the ensemble mean Newtonian power. Take its square root
and apply the periodic simple-ν bound to the joint volume and
realization average. Divide by the corresponding ΛCDM RMS. This ratio
of norms is a bound on an ensemble statistic. Individual realizations
can exceed it. Only the 25 Mpc/h cases above include actual QUMOND
solves in this job.

| Side (Mpc/h) | Full baryon-only bound / ΛCDM | Same k interval as the 25 Mpc/h box | Fraction of baryon-only Newtonian power at wavelengths >25 Mpc/h |
|---:|---:|---:|---:|
| 25 | 0.08273 | 0.08273 | 0 |
| 50 | 0.22059 | 0.05666 | 0.99925 |
| 100 | 0.18677 | 0.06172 | 0.99928 |
| 200 | 0.31433 | 0.06142 | 0.99995 |
| 400 | 0.36474 | 0.06103 | 0.99998 |
| 800 | 0.50594 | 0.06100 | 0.999994 |

With the same k interval the Fourier sampling still varies. The full
bound has not stabilized by 800 Mpc/h. Coherent bulk accelerations
can dominate this norm. A force difference across a galaxy, a tidal
field and the response of internal QUMOND forces to external modes
are separate quantities. The large-volume numbers use the archived
GR density conventions and require a gauge and background check
before precision interpretation. This does not establish a MOND
growth history or a lower limit on galaxy rotation speeds.

[Expected powers and summaries](field.json) · [Draws](draws.json) ·
[Calculation](../../tools/paired_seed_volume.py)
