# Fixed central region under spatial smoothing

Grammar 1778021 uses the same 96³ cells in the central L14 region
in all three snapshots at a = 0.01007596192292711. Each field covers
the surrounding 128³ cube. All cells pass the tracer and leaf tests.
The normalized kernel is proportional to (1−r²/R²)³ for r < R.
Each convolution uses full support. The [linear test](../peak_fixed_smoothing_1778020/)
checks the indexing. At each separation we subtract the mean vector
increment separately along each Cartesian axis as in the
[larger region](../peak_affine_force_1777979/).

The table gives the rms of the remaining LCDM increments divided
by their unsmoothed rms at each separation. Radii denote the outer
limit of the filter, not a Gaussian dispersion or a beam FWHM.

| Filter radius (cells) | 91 pc | 365 pc | 1458 pc |
|---|---:|---:|---:|
| 0 | 1 | 1 | 1 |
| 2 | 0.8872 | 0.9533 | 0.9895 |
| 4 | 0.7736 | 0.8775 | 0.9681 |
| 8 | 0.6401 | 0.7487 | 0.9100 |
| 16 | 0.4950 | 0.5849 | 0.7779 |

The residual QUMOND to Newtonian gas ratio changes by less than
0.001 at each separation. It is 8.135, 8.128 and 8.092 respectively.
For the 16-cell filter the QUMOND residual rms is 0.029–0.031% of
the LCDM residual rms. The two cosmologies have different input fields.
Within the central region the raw QUMOND residual is only 1.6–1.8%
of its full increment rms. In the larger sample the fraction was
5.3–5.6%. The size of the sampled region matters for gradient removal.

Smoothing damps physical fluctuations and numerical noise together.
It cannot identify a noise fraction or substitute for an evolution at
higher resolution. See the [mesh test](../peak_particle_phase_1778035/).
