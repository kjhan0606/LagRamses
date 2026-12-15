# Rotating-line recovery in DDO 133 noise

Grammar 1754039 completed on a2f52dd. We tested whether the velocity noise calibration changes when the emission shifts with azimuth. We sampled the [NRAO cubes](https://things.cv.nrao.edu/littlethings/ddo133/HI/) only in the four 320 × 320 pixel corners, more than 400 arcsec from the header centre. Each provides 36 overlapping translations of the six-ring aperture. The 144 placements share pixels and the two weightings share visibilities. No spectrum in the galaxy aperture was extracted. Corner rms ranges from 0.339 to 0.348 mJy/beam for natural weighting and 0.345 to 0.349 for robust. The corners can contain imaging residuals or unrelated emission.

We used the [P3 geometry and brightness maps](../ddo133_sidebands_1754028/README.md) at PA 20° and inclination 38.9°. Gaussian lines of fixed dispersion 8 km/s have the measured positive integrated intensity at each of 256 azimuths. We shifted them by the projected [mean circular speed](../ddo133_velocity_1753559/README.md) times cos φ, plus 1 km/s times cos 3φ and −0.5 km/s times sin 5φ. The control has zero circular speed and the same injection. All speeds use the extended stellar profile at M/L 0.5, robust gas mass, fine grid, point sampling, and zero halo offsets (indices 0, 5, 14).

We fit one constant and six cosine and sine terms per ring at orders 1, 3 and 5 using nonlinear least squares on 65 spectral channels. Rotating fits start with 25 km/s in the first cosine term and zero elsewhere. The control starts at zero. Noiseless recovery passed at absolute tolerance 1e-7 km/s. Every noisy fit converged to a maximum update below 1e-6 km/s. The table reports median sample standard deviations over twelve third-order coefficients, and the two outermost-ring standard deviations in cosine, sine order. All errors are in km/s.

| Rotation | Natural | Robust | Natural at 165″ | Robust at 165″ | Median paired correlation |
|---|---:|---:|---|---|---:|
| Zero | 0.083 | 0.122 | 0.131, 0.142 | 0.219, 0.227 | 0.799 |
| QUMOND | 0.086 | 0.121 | 0.148, 0.147 | 0.236, 0.240 | 0.788 |
| NFW | 0.084 | 0.122 | 0.146, 0.143 | 0.242, 0.238 | 0.787 |
| DC14 | 0.082 | 0.121 | 0.120, 0.131 | 0.228, 0.212 | 0.765 |

Median errors depend weakly on these rotation templates. The third and fifth harmonics here are common test signals. The experiment cannot rank gravity models. The synthetic spectra omit spatial mixing of velocity gradients by the beam, primary beam attenuation, variable dispersion and uncertain amplitudes. A forward model of the predicted signal needs these effects. Avoid treating the two reductions as independent.

[Trial arrays](trials.npz) contain truth (6 × 7) and fitted minus injected coefficients (144 × 6 × 7) ordered by placement, radius and constant, cos1, sin1, cos3, sin3, cos5, sin5. The first axis groups 36 consecutive placements per corner. [Diagnostics](analysis.log) · [Code](ddo133_rotline.py)
