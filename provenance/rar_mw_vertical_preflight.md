# Milky Way vertical-force preflight for RAR Paper III

## Geometry specified before reading measured forces

[Gaia DR3 analysis by Sylos Labini & Capuzzo-Dolcetta](https://doi.org/10.3847/1538-4357/ae7be7)
covers \(8.5<R<14\) kpc and \(|z|<2\) kpc. Its Figure 5 identifies
vertical profiles at \(R=9,11,13\) kpc. We used the radial locations
and methods, with no acceleration values read from the profiles.
For a forecast, define \(P\) at \((R,|z|)=(13,0.5)\) kpc and \(Q\)
at \((9,1.5)\) kpc. Give each window full widths of 0.5 kpc in
both \(R\) and \(|z|\). These are forecast apertures. An observational
application must verify the actual spatial weighting and the derivative
stencil's support.

Use the same nonnegative, normalized azimuthal weight at both windows.
The radial and vertical weights can vary between windows once normalized
within each azimuth and restricted to their declared supports. Reflect
the two hemispheres about an independently specified disc midplane and
retain their separate estimates for a disequilibrium check. The statistic
is the weighted mean of the restoring force divided by local \(|z|\),
with the same operation applied to the Newtonian baryonic field in
each window. A force averaged over a window and then divided by its
central height is a different statistic.

Write \(K=(g_{z,\mathrm{rest}}-g_{z,\mathrm{bar,N,rest}})/|z|\) and
\(D=\overline K_P-\overline K_Q\). For the centered ellipsoidal
mixtures aligned with the disc normal in Paper III, the fixed-azimuth
order is guaranteed across the two supports if
\[
q_0^2(R_{P,\min}^2-R_{Q,\max}^2)\ge
z_{Q,\max}^2-z_{P,\min}^2.
\]
Since every pair in the supports obeys the order, positive averaging at
each azimuth preserves \(D\le 0\). Shared azimuthal weights preserve
the same conclusion for the full apertures. The condition uses
\(q=a_3/\max(a_1,a_2)\) for each component.

| Outer and inner radius (kpc) | Minimum \(q_0\), centres | Minimum \(q_0\), full supports |
| --- | ---: | ---: |
| 13 and 9 (primary forecast pair) | 0.15076 | 0.19739 |
| 13 and 11 (geometry sensitivity) | 0.20412 | 0.28868 |
| 11 and 9 (geometry sensitivity) | 0.22361 | 0.31623 |

For the primary pair the supported cutoff is \(\sqrt{3/77}\).
Thus \(q_0=0.20\) is feasible for the nominal windows, with little
geometric margin. Re-evaluate the bound after any radial/vertical
leakage or midplane uncertainty. The adjacent-radius alternatives
cannot guarantee the order at \(q_0=0.20\) with these widths.
These are purely geometric results. They do not establish a positive
QUMOND contrast or give a bound on the shape of the Galactic halo.

## Decision before an observational comparison

Compute the contrast from converged Newtonian and QUMOND fields on
the same external baryonic density family. [Jurić et al. stellar
counts](https://doi.org/10.1086/523619) can constrain disc geometry,
and [Misiriotis et al.](https://doi.org/10.1051/0004-6361:20054618)
provide infrared stellar structure and gas profiles. Stellar counts
and near-infrared luminosities require an explicit mass normalization.
The gas prescription requires uncertainty in normalization, conversion,
and scale heights. Keep those priors independent of the vertical-force
test data. Use of infrared and gas observations to specify density
does not require a simulated dust or radiation field.

A positive contrast after varying the baryonic inputs and numerical
resolution motivates an observational comparison. For a Gaussian
contrast with known variance and a one-sided test of size 0.05,
80 percent power at a specified positive mean requires
\(D/\sigma_D\ge 2.4865\). For \(w=(1,-1)\),
\(\sigma_D^2=w^\mathsf{T}Cw\), where \(C\) is the covariance of
the two baryon-subtracted aperture estimates. Joint perturbations
must propagate the quantities shared by both windows, including
tracer scale height, Jeans derivatives, azimuthal selection, midplane
and baryonic mass. Model bias from disequilibrium or neglected tilt
terms needs its own bound or stress test.

The Gaia DR3 paper reports vertical-acceleration uncertainties that
can reach about 20 percent under its simplified Jeans treatment.
Section 3.4 uses an exponential tracer density and a finite-difference
dispersion gradient. Its individual force error estimates do not
supply the joint contrast covariance. A figure-based contrast would
therefore be exploratory. For a quantitative test, recover the survey
selection and spatial kernels and use the joint tracer inference to
measure or bound the covariance. [Bovy & Rix](https://doi.org/10.1088/0004-637X/779/2/115)
provide a distinct comparison at one fixed height with model-dependent
force estimates. Equal-height radial comparisons have a separate
analytic null and do not measure the primary two-height contrast.

## First field calculation

The [forecast driver](tools/rar_mw_vertical.py) solves the isolated
axisymmetric field equations and integrates \(K\) over the declared
windows using uniform volume weight and common azimuthal support.
The local stellar normalization is \(33.4\,M_\odot\,{\rm pc}^{-2}\)
from [McKee et al.](https://doi.org/10.1088/0004-637X/814/1/13),
placed at an adopted solar radius of 8.2 kpc. Treating the Jurić
thick-to-thin star-count ratio as a midplane mass ratio is a fiducial
assumption. The gas model uses the two hydrogen masses and exponential
geometry of Misiriotis et al. with a 1.36 helium and metal multiplier.
The central component is approximated by a spherical Plummer
profile with scale 0.65 kpc. The explored central masses of
\(1.2\) to \(2.0\times10^{10}\,M_\odot\) bracket models informed
by infrared tracers and inner-Galaxy kinematics in
[Portail et al.](https://doi.org/10.1093/mnras/stw2819).
No Gaia vertical acceleration in the target apertures enters these
choices. The forecast uses the same simple QUMOND interpolation as
the prior isolated galaxy calculation.

The finite sensitivity set varies the stellar normalization, thin-disc
length, both stellar heights, gas normalization and central mass. The
independent subtractions compare each QUMOND total field with each
Newtonian baryonic template in the set. Neither the parameter grid
nor its pairwise subtractions define a posterior or cover every
baryonic uncertainty. The run compares two radial and angular
resolutions and repeats the fiducial calculation on a wider domain.
Forces divided by height and their contrasts are tabulated in units of
\(10^{-11}\,{\rm m\,s^{-2}}\,{\rm kpc}^{-1}\).
