# How much initial force can QUMOND supply in this box?

Grammar 1757515 (0bf2a272) used the same [restricted modes](../qumond_parent_spectra_1757442/README.md)
before CIC assignment or evolution. We compare volume RMS proper
peculiar accelerations at z = 49. In this 25 Mpc/h box, 0 < |j| ≤ 7,
or k ≤ 1.75929 h/Mpc. The linear ΛCDM total gives 2.95576 × 10⁻¹¹ m/s².
The same primordial phases and amplitude enter both baryon transfers.

For the simple interpolation law, let u = ν(|g_N|/a₀) g_N with
a₀ = 1.2 × 10⁻¹⁰ m/s². At zero external field,
|u|² = |g_N| |u| + a₀ |g_N| pointwise. Write N and U for the volume
RMS magnitudes of g_N and u. Cauchy–Schwarz on the first term and
mean |g_N| ≤ N give U² ≤ NU + a₀N. The periodic QUMOND solution
is the longitudinal projection of u with the mean removed. That
orthogonal projection cannot increase its L² norm. Therefore

    RMS(g_Q) ≤ U ≤ N/2 + sqrt(N²/4 + a₀N).

The bound applies to the full periodic field with these input modes.
It need not hold for a selected annulus or a pointwise acceleration.
The numerical projection also discards Nyquist planes. The [solver](../../tools/paired_seed_force.py)
uses signed density modes for both gases and minus the divergence of
the displacement for the linear CDM field. Parseval checks tie all
four Newtonian fields to the previous archive. Three manufactured
tests exercise saturation, oblique modes and a one-dimensional solution.

| Input to QUMOND | Newtonian RMS (m/s²) | QUMOND RMS (m/s²) | Bound / ΛCDM | QUMOND / ΛCDM | Vector cosine with ΛCDM |
|---|---:|---:|---:|---:|---:|
| Baryon-only GR | 5.04929e−14 | 2.44283e−12 | 0.08414 | 0.08265 | 0.69702 |
| Gas from ΛCDM | 3.99275e−12 | 2.30774e−11 | 0.81117 | 0.78076 | 0.99345 |

The second row keeps the ΛCDM gas modes and removes all CDM before
the QUMOND solve. It is a fixed-gas control with no independent
growth model. From 64³ to 128³ the relative RMS changes on retained
modes were 9.12 × 10⁻⁶ and 4.39 × 10⁻⁵, respectively. The full
128³ vector gaps divided by the ΛCDM RMS were 0.9443 and 0.2415.

The large change with gas input precedes any time update. A difference
between the two cosmological branches cannot be attributed solely to
the force law. The result is conditional on the GR transfers, periodic
volume, cutoff and zero external field. No AMR accuracy, MOND linear
growth, final galaxy RAR or model exclusion follows.

[All three meshes](field.json) · [Tests](regression.log) · [Job](job.sbatch)
