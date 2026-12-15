# Positive halo quadrupoles and gas motions in NGC 1744

Grammar 1758197 at 11758ce2 uses the [stellar reconstructions](../ngc1744_centres_1751479/README.md), 512³ gravity grid with a 64 kpc period, and [medium tracer mesh](../ngc1744_refinement_1758073/README.md). This is a stress test of the spherical control. Halo shapes deliberately use the predicted QUMOND force as a target. They have no cosmological prior and are not independent predictions from halo evolution. Observed velocities stay withheld.

## Construction

The [driver](../../tools/ngc1744_oval.py) retains the nominal NFW monopole. Between 64 and 256 arcsec take shell averages of the NFW density from increments of G M divided by increments of r³. Shell boundaries are 0.5 arcsec apart. In each shell the added density is the shell average times sin²θ Re[c exp(2iφ)]. This integrates to zero over solid angle. The spherical reference retains its analytic radial force. The shell perturbation vanishes outside the annulus. Its amplitude is at most 30 percent of the shell average. For NFW the absolute log slope is at most three, so even at the outer edge the perturbation is at most 0.30 (64.5/64)³ times the local density. The total stays positive.

Use the [DDO 133 Poisson kernel](../ddo133_quadrupole_1754656/README.md) with its derivative and optimality checks, verified against the original source. Compare the four-zone basis with 1 arcsec shell averages and check its sum against a single radial zone. Choose c by least squares on the radial and tangential m=2 accelerations of QUMOND minus Newtonian baryons. One fit uses a single complex coefficient. Another uses four coefficients over equal 48 arcsec intervals. Rotate the latter pattern by +45°, −45° and 90° for controls. The rotating perturbation shares the disc pattern speed and 5 Myr turn-on. No live halo response is included.

## Selection

For each shape and stellar reconstruction, the two laws choose their own pattern speed and epoch from the H I density quadrupole. There are 54 histories per law counting epochs. The damping rate is half the local angular speed. Evaluating 6 variants, 4 stellar cases, 3 speeds and 2 laws gives 144 integrations through 180 Myr. QUMOND is repeated as a regression control. All its ring and audit values and the spherical NFW tables must match [the earlier calculation](../ngc1744_damping_1757954/README.md). Fit the smooth log C1 ratio only after selection. Omitted-ring estimates exclude one ring from the morphology and trend fits in turn. Everything uses one galaxy.

## Results

All values in the table are ranges over the same four stellar reconstructions. The force column is the norm of the residual complex radial and tangential m=2 acceleration divided by the spherical-control residual. The other columns are LOS RMS in km/s.

| NFW perturbation | Force residual | Third gap | Omitted third gap | C1 shape gap |
|---|---:|---:|---:|---:|
| Spherical | 1 | 1.040–1.386 | 0.985–1.423 | 0.137–0.229 |
| One zone | 0.612–0.631 | 0.406–0.526 | 0.539–0.917 | 0.143–0.232 |
| Four zones | 0.480–0.584 | 0.482–0.576 | 0.488–0.612 | 0.046–0.136 |
| Four zones +45° | 1.197–1.264 | 1.257–1.334 | 1.274–1.373 | 0.211–0.275 |
| Four zones −45° | 1.197–1.264 | 0.957–1.304 | 0.898–1.281 | 0.081–0.210 |
| Four zones +90° | 1.589–1.721 | 1.758–2.441 | 1.579–2.440 | 0.392–0.405 |

The single-zone fractional coefficients span 0.230–0.300 and reach the imposed cap for B. The relative shell-basis change is below 0.000026. In each stellar case the four-zone fit gets closer to the target m=2 force and reduces the C1 shape residual more than the single-zone fit. Yet the single-zone fit gives the smaller third harmonic gap on all six fitting rings. It also has lower H I quadrupole error than QUMOND in A, C and D for both fitted and omitted density estimates. B reverses the ordering. The two ±45° controls have equal force residual norms and different kinematic responses. The +90° solutions all reach the upper time limit of 180 Myr.

These examples undermine a universal 1 km/s separation from the entire halo family. The residuals are not lower bounds over physical halos. The force match used QUMOND and the rotations also changed the preferred pattern speed and age. A population prediction needs independently constrained halo amplitudes and orientations, with a separate comparison at matched histories.

[Coefficients](products/coefficients.csv) · [Selections](products/selected.csv) · [Omissions](products/folds.csv) · [Ring data](products/rings.csv) · [Integration checks](products/checks.csv)
