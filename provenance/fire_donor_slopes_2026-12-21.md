# How much do the baryons tell us about the outer rotation curve?

The answer depends strongly on which galaxies enter the comparison.
In six FIRE-2 Core galaxies, a prediction based on the other five dark haloes
gives a smaller rms slope error than QUMOND. Remove m11b and the order
reverses. The result also depends on whether we score circular velocities
or the motion of the gas.

## What the comparison measures

We use the [eight FIRE-2 zooms](fire_halo_limits_2026-12-21.md) at snapshot
600. The Core sample excludes m11c and m11v, which use MHD+ physics. We
measure the slope β of log circular speed against log radius by least
squares with equal weights. Six rings at 7.25–9.75 kpc, 0.5 kpc apart,
pass the common numerical cuts. At 10.25 kpc m11i fails the effective
particle count cut. The log acceleration slope over the same rings is
2β − 1. Rotation speed here follows the azimuthal mean of the inward
radial acceleration in the disc plane.

For each target galaxy we compute three predictions at fixed physical radii.

* We add the target's Newtonian baryonic force to the geometric mean of
  the dark matter forces in the other galaxies. Each dark matter force
  is the difference between total and baryonic gravity in one simulation.
  The resulting galaxy has never evolved with that combination of components.
* As a control we take the geometric mean of the other galaxies' total
  forces. This control uses no information about the target's baryons
  for its intrinsic rotation curve.
* We solve the static QUMOND field equation for the target's stars and
  gas, with no dark halo or imposed external field. All calculations
  use the same 20 kpc source aperture.

Only the scoring step uses the target's total gravity for its own
forecast. Earlier work used these galaxies to choose the radial range
and study possible signals. The comparison is exploratory. FIRE-2 supplied
both the baryons and the reference circular speeds from ΛCDM evolution.

[Figure in PDF](results/rar_fire_donortest_1797845/slopes.pdf) ·
[Individual slopes](results/rar_fire_donors_1797748/results.csv) ·
[Predictions after exclusions](results/rar_fire_donortest_1797845/forecasts.csv)

![Outer slopes and sensitivity to galaxy selection](results/rar_fire_donortest_1797845/slopes.png)

The grey line spans the predictions from substituting one halo at a time.
It measures the range of this particular sample. In six of eight cases
the QUMOND slope falls within it. The simulation itself lies outside the
range for m11b and m11d. Panel (b) drops the indicated galaxy entirely
before repeating the prediction for every remaining galaxy.

## Error in the intrinsic slope

| Sample | Galaxies | Baryons + other haloes | Mean total | QUMOND | Empirical RAR |
|---|---:|---:|---:|---:|---:|
| All | 8 | 0.0998 | 0.1095 | 0.1976 | 0.1451 |
| All except m11b | 7 | 0.0899 | 0.1171 | 0.1054 | 0.0891 |
| All except m11d | 7 | 0.0572 | 0.0542 | 0.2095 | 0.1505 |
| Core | 6 | 0.1220 | 0.1294 | 0.2163 | 0.1603 |
| Core except m11b | 5 | 0.1120 | 0.1440 | 0.0958 | 0.0910 |

Values are [rms errors](results/rar_fire_donortest_1797845/deletions.csv) across galaxies
for a 512³ grid in a 64 kpc box. The empirical RAR is a separate local
acceleration law with a₀ = 1.2 × 10⁻¹⁰ m s⁻². For the full sample, the
first prediction gives an rms error of 0.0998–0.1001 across the three
meshes, including 256³ in 64 kpc and 384³ in 96 kpc. Changing the
sample has a larger effect. For example, m11b has β = 0.088, compared
with 0.245 from the substituted haloes and 0.572 from QUMOND. In m11d
the corresponding slopes are 0.364, 0.151 and 0.292.

When we [reassign the baryonic profiles](results/rar_fire_donors_1797748/shuffles.csv)
while fixing each target's list of other haloes, 14.1% of the 40,320
assignments match or improve on the original rms error. In the Core
sample this fraction reaches 24.2% of 720 assignments. The training
sets overlap. This exercise describes the sample and gives no calibrated
significance for a test of gravity.

Across the [two-galaxy exclusions](results/rar_fire_donortest_1797845/sensitivity.csv),
the prediction with substituted haloes beats QUMOND in 27 of 28
subsamples of the eight galaxies and 11 of 15 Core subsamples. Against
the mean total field it wins in 21 of 28 and 8 of 15, respectively.
These counts agree on all three meshes. The overlapping subsamples
do not supply independent trials.

## What we would infer from the gas

[Figure in PDF](results/rar_fire_donortest_1797845/projected.pdf) ·
[Unscaled speeds by ring](results/rar_fire_donorgas_1797763/rotation.csv) ·
[Errors in speed](results/rar_fire_donortest_1797845/speed_summary.csv) ·
[Errors in slope](results/rar_fire_donortest_1797845/galaxies.csv)

![Gas and projected circular velocity profiles with a 2 kpc beam](results/rar_fire_donortest_1797845/projected.png)

We view each galaxy from eight azimuths at inclination 60°. For each
circular field we replace the gas velocities with projected circular
velocities at the gas positions. We also measure the original gas
motion. The neutral gas weights, viewing geometry, Gaussian beam and
azimuthal cosine fit are the same in every case. The beam acts separately
on intensity and the unnormalised first moment. We assume known geometry
and add no noise. The gas evolved only in the FIRE-2 potential.

We require at least ten usable rings, each with at least 1% of the
flux and at least 20% on either side. At least 90% of the usable flux
must share a sense of rotation. The intensity-weighted rms velocity
residual must be at most 20% of the fitted rms field. All six outer
rings must be usable and all fitted speeds positive. With a 1 kpc beam
only m11b qualifies. At 2 kpc we have eight views of m11b, one of m11c
and one of m11h. The figure shows the median at each radius and shades
the full range of gas speeds in m11b. No speed has been rescaled.

| Galaxy | FIRE-2 circular | Baryons + other haloes | Mean total | QUMOND |
|---|---:|---:|---:|---:|
| m11b | 1.23 | 12.36 | 22.34 | 9.52 |
| m11c | 11.83 | 8.80 | 6.19 | 20.38 |
| m11h | 11.18 | 3.93 | 18.14 | 19.30 |

Entries give the rms speed error in km/s relative to the gas across
the six rings for the 2 kpc beam, followed by the median over views.
In m11b QUMOND comes closer to the gas in speed than the prediction
with substituted haloes, but its median absolute slope error is 0.370
against 0.102. The mean total field has the smallest slope error
(0.025) and the largest speed error. In m11c the circular control
exceeds the gas speed by 11.82 km/s on average with an rms variation
of only 0.28 km/s about that offset. In m11h the gas gives β = −0.084
and the projected circular control gives +0.227. The difference of
0.311 exceeds the separation of 0.097 between the two gravity
predictions in that view. A regular velocity map alone does not
guarantee that the gas traces circular motion in the outer rings.

For the zoom comparison, measure the force and gas velocity separately
in each gravity model. In particular, check the radial variation in the
difference between the two before interpreting a change of slope as a
signature of the force law. This diagnostic cannot distinguish pressure
support, radial flow, warps or other sources of that difference on its own.
A new independent sample is necessary for an observational test.

## Reproduction

* Grammar [1797748](results/rar_fire_donors_1797748/) generated the
  [intrinsic predictions](tools/rar_fire_donors.py).
* Grammar [1797763](results/rar_fire_donorgas_1797763/) projected the
  [gas and circular fields](tools/rar_fire_donorgas.py). The adjoint
  calculation reproduced the direct gas fits within 10⁻⁷ km/s.
* Grammar 1797830 first recomputed the slopes after removing galaxies.
  [1797845](results/rar_fire_donortest_1797845/) reproduced all four tables byte for byte,
  added the [speed comparison](tools/rar_fire_donortest.py), and
  checked all valid slopes against the ring velocities on the fine mesh.
  Each run checked its source manifests. The compact archives include
  the job scripts, source revisions and hashes. No observed rotation
  data, new simulations, snapshots or backups entered these jobs.
