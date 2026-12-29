# A sudden external field first changes radial motion in DDO 154

[Comparison figure](disc.pdf) · [Initial conditions and definitions](../../iv_live_design.md) ·
[First-step validation](../iv_live_1894544/) · [Simulation logs and tables](../iv_live_1894557/)

Grammar job 1894557 evolved the same 128³ gas disc for 95 steps
in each of three potentials. At 5.88 kpc a tenfold increase in the
perpendicular Newtonian field lowers the azimuthal speed by 0.34 km/s
and raises the outward speed by 3.67 km/s after 20 Myr. The response
to a sudden change in gravity is primarily radial at this early time.
The initial gas disc was prepared in QUMOND with zero external field.
All three calculations can have transients. The Newtonian control
uses a fixed NFW halo. A uniform acceleration cancels in its freely
falling frame. It cannot predict how a live cosmological halo responds
to environment.

| Branch | Time (Myr) | Rotation at 5.88 kpc (km/s) | Outward speed (km/s) | D from gravity (dex) | D from rotation (dex) |
| --- | ---: | ---: | ---: | ---: | ---: |
| [QUMOND, 0.003 a₀](../iv_live_1894557/weak/final.csv) | 20.119 | 43.634 | −0.265 | +0.06125 | +0.02614 |
| [QUMOND, 0.03 a₀](../iv_live_1894557/strong/final.csv) | 20.048 | 43.294 | +3.407 | −0.08575 | +0.02674 |
| [Newtonian + NFW](../iv_live_1894557/halo/final.csv) | 20.056 | 43.414 | +2.132 | −0.13970 | +0.01775 |

## Why gravity and rotation give different answers

The top left panel shows the square root of radius times the inward
midplane acceleration. The top right shows the mass weighted mean
azimuthal gas speed. The bottom left gives the strong minus weak
velocity components. The bottom right compares the intrinsic gas
contrast with its recovery from simulated spectra. The ordinate in
that panel is in thousandths of a dex.

D is the outer minus inner mean log acceleration residual relative
to the empirical RAR. The inner radii are 2.35–3.53 kpc and the
outer radii are 4.70–5.88 kpc. Both windows have low acceleration.
For the QUMOND branches the difference in D from gravity is
−0.14700 dex. For the gas it is +0.000601 dex. The
[decomposition](../iv_budget_1894630/terms.csv) shows that
+0.000538 dex comes from the change in the baryonic reference and
only +0.000063 dex from the change in the radial dependence of the
rotation speed. The sign of D alone can therefore obscure how
the gas moves.

At seven radii the strong field produces more outward radial motion.
The initial force difference times the shorter duration predicts
the [radial response](../iv_radial_1894598/summary.json) to within
2.21 per cent in relative L2 norm after scaling the two changes to
a common time. The scaling changes any radial difference by less
than 0.001 km/s. This linear estimate is a sensitivity check.
The snapshots differ in time by 0.0705 Myr.

## Projection and numerical limits

The [idealised spectra](../iv_spectrum_1894589/recovery.csv) give
strong minus weak contrasts from −0.000127 to +0.001739 dex.
At 1 kpc beam width the recovered sign differs from that of the
gas contrast for inclinations of 40 and 60 degrees. The
[injection control](../iv_spectrum_1894582/) recovered the sign
of a much larger imposed signal in every view. The nine views are
correlated. They assume known geometry, no noise, a fixed line
width and emissivity proportional to total gas mass. No observed
H I velocities enter these comparisons.

The gas mass changes by less than 3e-16 in relative terms in each
branch. The snapshot forces agree with the discrete solves of the
updated densities to within 0.055 per cent in relative L2 norm.
The force in a snapshot precedes the last gas update. This comparison
cannot establish spatial convergence.

The [budget check](../iv_budget_1894630/budget.json) finds losses
of 0.104–0.107 per cent in total axial angular momentum. The standard
log variable econs includes squared fields in both calls to force_fine
for QUMOND in revision c535cd66f. For a separate check we estimated
field work by integrating minus the potential against the density
increment along a straight interpolation between the two densities.
Gas energy change minus this estimate is 3.19, 2.01 and 1.46 per cent
of initial gas energy for weak, strong and halo runs. Refining the
quadrature changes the ratios by less than 2e-8. This test cannot
recover the actual path or establish a conserved discrete QUMOND
energy. The difference warrants a resolution and flux check before
interpreting small velocity shifts quantitatively.

Use the result to distinguish early gas motion from a relaxed
rotation curve. The short adiabatic tests omit radiative cooling,
feedback and live stars. They establish neither a survey detection
nor a preference between cosmologies. A subsequent comparison should
include an independently prepared seed and check the response to a
gradual field change over a substantial part of an orbit.

## Reproduction

Grammar jobs 1894598, 1894589 and 1894630 read the outputs of
1894557. Job 1894638 reads their compact tables. Each result
directory has a revision and an artifacts.sha256 manifest. The
three endpoint HDF5 files total 1,344,875,544 bytes on Grammar.
Input manifests reference the original files there.
