# Angular stellar structure in the Circinus radial window

Grammar 1761639 at ba1fdfee retained the [seventeen overlapping triples](../circ_sky_1761614/README.md) selected using axisymmetric light. The [analysis](../../tools/circ_odd.py) repeats the photometry and checks the light table byte for byte. No kinematics enter. For each of the 64 light reconstructions split 8 arcsec rings into 16 or 32 sectors on the deprojected disc. Take the median sky-subtracted pixel value, set negative sector weights to zero and normalize the weights to preserve each ring luminosity. Use uniform light when any sector has fewer than five pixels or no positive weight remains.

The even control averages diametrically opposing sectors. The full reconstruction retains the measured sector contrast. The outer variant removes only the odd contribution inside 64 arcsec. For each Plummer length integrate 2048 azimuths, subtracting the central acceleration projected on the same ray. The code checks uniform sector weights against the independent [ring kernels](../lvhis_ring_1761575/README.md) and checks opposing equality for the even control. In fields.npz, r gives the tested triples in arcsec. The stellar fields use the label order followed by sorted unique radii, opposing side and ray index in units of 10⁻¹¹ m/s² per unit W1 mass-to-light ratio.

[Each trial](trials.csv) uses the maximum log ratio across 33 opposing pairs in a triple. A nonpositive projection fails. The best column gives the smallest such mismatch over the frozen window. The [summary](summary.csv) counts trial labels with at least one pass at 0.05 dex and the intersection across all 256 labels for each construction. These labels are correlated sensitivity tests.

## Results

| Stellar reconstruction | 16 sectors, trials with a pass | Best mismatch (dex) | 32 sectors, trials with a pass | Best mismatch (dex) |
|---|---:|---:|---:|---:|
| Even | 256 | 0.00719 | 256 | 0.00709 |
| Full | 0 | No positive triple | 0 | 0.57489 |
| Outer | 0 | 0.10856 | 0 | 0.11688 |

The even model retains all seventeen triples for all trial labels at both sector counts. With full 16-sector weights, every triple has at least one nonpositive projection. The outer variant improves the best mismatch at both sector counts but still exceeds twice the tolerance. Thus the common match is conditional on enforcing opposing symmetry in the light. Removing central odd light alone is insufficient.

Keep the velocity blind. Foreground contamination, the central reference acceleration, deprojection and beam resolution still limit interpretation. In particular a nonpositive projected acceleration in this reconstruction need not describe the actual gas dynamics. These results establish sensitivity of the selection to light asymmetry and cannot distinguish gravity laws.

Verify with `sha256sum -c artifacts.sha256`.
