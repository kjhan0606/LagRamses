# Monte Carlo check of direct angular force noise

Grammar 1764428 at 2f90926a sampled 1024 independent isotropic NFW particle sets per stellar normalization. Each realization uses 2048 particles inside four times the outer force radius. The selected ray has the full ensemble variance by rotational symmetry. For the first realization at either mass we independently evaluate the Cartesian particle routine on all disc azimuths and compare its first ray. Six nested degree cutoffs share each sample.

The [measured RMS](draws.csv) is 1.0004–1.0477 times the predicted RMS. The largest absolute departure in mean power is 2.29 estimated standard errors. These tests evaluate sampling under the specified distribution, without halo substructure, softened gravity, a fitted centre or gas evolution. Projecting to another particle mass assumes the independent-particle scaling in [the direct force calculation](../tkernel3351_1764419/README.md).

[Finite apertures](apertures.csv) give the fraction of shot-noise variance omitted outside the cut and the enclosed particle count expected for L13. Beyond 1.5 times the outer radius (7.64 kpc), this omitted fraction is below 0.042 percent for both degree 9 and degree 25 in both models. This bounds only the isotropic sampling variance. Coherent external tides require a separate aperture comparison on actual zoom data. No observational velocity field enters this calculation.

Verify with `sha256sum -c artifacts.sha256`.
