# Can a centred halo reproduce both NGC 1744 acceleration bends?

## Input and question

[The spherical comparison](../g480_pm_1760467/README.md) gave positive separation from the sampled spherical control when stellar coordinates were retained. Use the same A and C maps and the same 152 and 168 arcsec bends. Each of the 16 source choices has its own target pair. For each choice ask whether a single three-dimensional density reproduces both QUMOND minus NFW differences. The halo is explicitly adjusted after seeing the synthetic targets. No observed velocities enter.

## Construction

[Grammar 1760528](g480_asym_1760528/summary.txt) at ceb15c10 uses a truncated NFW sphere with the original photometric mass and concentration. Multiply its density by

    1 + a(s) P1(mu) + b(s) P3(mu)

where s is spherical radius, mu is the cosine relative to the positive disc major axis and P denotes a Legendre polynomial. The perturbation is zero outside 2–20 kpc. Use linear interpolation with zero endpoint coefficients. Every spherical shell retains its mass. Zero integrals of a times s and a divided by s² against shell mass enforce unchanged centre of mass and zero extra acceleration at the origin. The octupole has neither dipole moment. The [linear program](../../tools/g480_asym.py) minimizes the maximum of |a| + |b| over the knots with a cap of one. This bounds fractional density deviations at every angle. It can overestimate the actual peak deviation.

For the decreasing-density family require |a − a′/k| + |b − b′/k| ≤ 1 where k = −d ln rho_NFW/ds. This sufficient condition forbids a radial density increase in any direction. On each segment the signed combinations of the two expressions are monotone, since 1/k = s(rs+s)/(rs+3s) has derivative at most one for positive s. Test both one-sided endpoint limits. Infeasibility applies only to this restricted family.

For degree l a shell contributes G dM/r² times the coefficient at s, the Legendre polynomial of the target direction and 1/(2l+1). Multiply by (l+1)(s/r)^l for s below r and −l(r/s)^(l+1) for s above r. Opposite rays double each odd contribution. Average the original eleven pairs, then apply the same log-radius bend weights. The code splits at every target radius and knot and compares 24 and 48 point Gaussian quadrature.

## [Fits](g480_asym_1760528/fits.csv) and [density coefficients](g480_asym_1760528/profiles.csv)

Counts give the number of matched source variants out of 16. The last column gives the range of optimized coefficient bounds for successful decreasing dipole plus octupole fits.

| Knot step (kpc) | Octupole alone, decreasing | Dipole plus octupole, decreasing | Peak budget |
|---|---:|---:|---:|
| 2 | 0 | 0 | — |
| 1 | 0 | 9 | 15.10–51.39% |
| 0.5 | 7 | 16 | 12.34–21.04% |
| 0.25 | 7 | 16 | 11.41–19.56% |

Releasing the radial decline constraint permits all 16 targets at every spacing for either angular family. Knot spacing controls flexibility. It does not measure the coherence length of actual haloes. The optimization imposes no distribution function, equilibrium, formation history or population prior.

## Potential check and angular information

[Grammar 1760543](g480_recover_1760543/checks.csv) at 9bd4fb8d checked all 55 feasible profiles at 0.25 kpc spacing. The [second calculation](../../tools/g480_recover.py) integrates the potential with kernel min(r,s)^l / max(r,s)^(l+1), then takes a four-point radial derivative with steps 0.001 and 0.0005 kpc. It uses the original 64 directions and six radii from each saved gravity solution. The maximum absolute mismatch of either fitted sector mean is below 5 × 10⁻²⁴ m s⁻². This checks numerical consistency of the construction.

For the 16 radially nonincreasing dipole plus octupole cases the RMS over both bends and all 64 directions is 3.55–4.21 × 10⁻¹² m s⁻² before the fit and 3.46–4.09 × 10⁻¹² m s⁻² after it. Project the initial QUMOND minus NFW contrast onto the sine and cosine harmonics of orders one and three separately for each bend. The remaining RMS is 72.6–76.7% of the original RMS. This is an amplitude ratio. The projection allows more freedom than the aligned profiles. Antipodal subtraction removes even orders. The remaining harmonics start at order five and include any sampling or mesh artifacts.

Thus two angular averages alone admit explicit mass-preserving density alternatives. The directional residual is a candidate for a test with resolved maps. Its interpretation requires stability under source reconstruction and mesh refinement, higher halo multipoles, gas response, beam smoothing, emission masks and noise. Neither triple passes the original matched-acceleration selection. Do not use these fits to assign physical halo occurrence rates or infer a preferred gravity law. No observed velocity was needed.

Run sha256sum -c artifacts.sha256 inside each archived subdirectory. Parent manifests refer to the isolated run directories and original analysis inputs.
