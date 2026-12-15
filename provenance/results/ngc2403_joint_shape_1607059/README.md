# Where do the NGC 2403 rotation curves differ?

Grammar Slurm job 1607059 used 64 SPARC rings at 1.06–20.87 kpc and an adopted distance of 3.16 Mpc. Both field predictions use the same prescribed stellar and gas profiles. The Newtonian comparison adds a spherical NFW halo with parameters assigned from photometry and population relations. The run reads the archived field and halo tables. [Inputs and analysis design](../ngc2403_external_halo_1324385/README.md#joint-shape-comparison-on-the-64-sparc-rings)

## Model separation at two radial scales

The distance $D$ measures the difference between the two predicted log-acceleration profiles in units of the assumed shape errors. Each three-ring contrast removes a power law in radius. The 178 overlapping contrasts span 62 independent coordinates. The calculation includes the covariance between contrasts that share rings. The local tests give each interval a separate normalization and slope and combine the remaining shape information across intervals. A change in bin origin tests the effect of placing a feature near an edge.

| Radial intervals | Bin origin (kpc) | Independent coordinates | D at M/L = 0.5 | D at M/L = 0.7 |
| --- | ---: | ---: | ---: | ---: |
| Full curve | — | 62 | 5.793 | 3.732 |
| 2 kpc | 0 | 42 | 0.568 | 0.427 |
| 2 kpc | 1 | 44 | 0.589 | 0.270 |
| 4 kpc | 0 | 52 | 0.919 | 0.596 |
| 4 kpc | 2 | 52 | 0.873 | 0.709 |

The table assumes the nominal photometric halo and independent ring velocity errors. Most of the expected separation disappears once the trends within each interval are free. For the nominal halo, the local distance also stays below one for each of the two assumed correlated error models (correlation lengths 0.5 and 2 kpc). Across all nine halo choices, three covariance assumptions and four placements and widths of the intervals, the largest local distances are 1.63 and 1.01 at stellar M/L of 0.5 and 0.7, respectively. These sensitivity cases describe one galaxy. Removing the trends can also absorb part of a genuine feature.

## Comparison with the observed curve

With independent ring errors and the nominal halo, the full-curve shape residual gives χ² of 700.3 for QUMOND and 625.4 for baryons plus NFW at M/L = 0.5. At M/L = 0.7 the values are 597.7 and 625.3. The model closer to SPARC changes with the stellar mass, and all four values greatly exceed 62. The calculation conditions on the quoted velocity errors, the adopted baryonic profiles and the prescribed halo. Measured inter-ring covariance and uncertainties in disc geometry and the mass model would be needed to interpret the residuals as a gravity test.

## Sensitivity to periodic box size

The archived 64, 96, 128, 192 and 256 kpc boxes use the same baryonic source and 0.125 kpc cells. We recomputed the shape comparison with the baryonic acceleration from each box and held the nominal photometric halo fixed. At 256 kpc the recomputation reproduces the ten corresponding independent-error rows of Grammar job 1607059. [Input field tables](../ngc2403_fr02_boxes_20261118/README.md)

| Stellar M/L | Full-curve D at 64 kpc | Full-curve D at 256 kpc | Largest local D over all five boxes | Largest local change in the model difference from 192 to 256 kpc |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 4.218 | 5.793 | 0.946 | 0.0028 |
| 0.7 | 2.937 | 3.732 | 0.709 | 0.0027 |

The last column is the norm of the change in the signed model difference after projection and normalization by the assumed ring errors. The local rows use the same 2–4 kpc intervals and bin origins as above. All five boxes give local distances below one. The cell width stays fixed, so the comparison measures the box effect at the sampled resolution. [Numerical results and hashes](periodic_shape.json) · [Calculation](../../tools/ngc2403_joint_box_shape.py)

## Reproduction

The [CSV](joint_shape.csv) contains 720 distinct scenarios and radial selections, including individual unshifted bins and two further stellar M/L values. A separate check fitted an intercept and log-radius slope by generalized least squares on the original rings. The rank, model distance and both χ² values agreed for all 240 nominal-halo rows across all three covariance assumptions. The signed χ² differences agree with direct subtraction in all 720 rows.

Grammar ran [the submitted script](job.sbatch) at [the recorded revision](revision.txt) in 4 s on one CPU. The [Slurm record](slurm_accounting.txt) contains the exit codes and peak step memory. Run `sha256sum -c artifacts.sha256` in this directory to verify the archived table, script and revision.

## Separation with uncertain stellar and halo parameters

A fixed pair of profiles gives a conditional classification rate. A rule intended to distinguish the two model families must also distinguish the closest pair in the admitted grid. We compare the four archived stellar mass-to-light values and the nine photometric halo assignments using the same covariance and projection as in the fixed-pair comparison. One calculation pairs predictions at the same stellar mass-to-light ratio. The second lets each model use a different value from the same external grid. Neither calculation fits the observed ring speeds or assigns weights to the parameter settings.

For equally likely fixed predictions with common Gaussian errors, the greatest achievable balanced accuracy is the standard normal cumulative distribution evaluated at half the distance \(D\). For any classification rule, the balanced accuracy on the closest pair bounds the worst-pair balanced accuracy from above. A larger model grid can lower the bound. The grid makes no assertion about uncomputed profiles or the model probability for the observed galaxy.

The archived same-stellar-mass rows already contain a local pair at \(D=0.2654\) with independent ring errors. The pair uses stellar M/L of 0.7, a two-kpc bin width shifted by 1 kpc, and the halo assignment with stellar-relation offset +0.15 dex and nominal concentration. The corresponding accuracy ceiling is 55.3 per cent. With the full-curve projection, the closest of the archived same-mass pairs under the same errors has \(D=2.249\) and a ceiling of 87.0 per cent. The two bounds refer to different retained shape information.

The [Grammar runner](../../tools/ngc2403_joint_shape.sbatch) accepts the full revision followed by the family argument. It reports the closest pair under each stellar mass assumption for each covariance and radial projection. It requests one CPU, 1 GiB and five minutes and produces no field outputs. The independent-mass calculation awaits submission. The synthetic comparison verifies that exact overlap can occur across different stellar mass assignments even when every same-mass pair remains separated.

## Can any nonnegative spherical halo reproduce the ring speeds?

A separate [calculation](../../tools/rar_pilot_mass.py) uses the 64
archived rings at each of the four stellar masses and the five shared
outer rings in [NGC 7793](../ngc7793_outer_holdout_20261203/README.md).
The radial data already give deprojected rotation speeds. No opposite
sightlines or systemic velocities can be recovered from the tables.
Use each observed tracer separately and repeat with the calculated
QUMOND speeds as targets. The latter test measures how well a spherical
halo can mimic the sampled QUMOND curve even before noise. The NGC 2403
photometric NFW curve serves as a positive control.

Let V be the catalogue speed, b the Newtonian baryon speed and R the
catalogue radius. At nominal geometry the mass variable is G M(<R).
For NGC 2403 also vary the distance from 3.00 to 3.32 Mpc and the
inclination from 60 to 66 degrees for the observed target alone. Keep
the angular matter distribution and mass-map deprojection fixed. In
catalogue speed units the squared baryon speed becomes t b², where
t = (D/3.16 Mpc) (sin i / sin 63°)². The adjusted mass variable
R (V² − t b²) differs from physical G M by a common positive factor.
Ordering and nonnegativity therefore survive the change of units.

For tolerance e and scale s, the admissible mass variable lies between
R [max(V − e s, 0)² − t b²] and R [(V + e s)² − t b²]. Each lower
endpoint must lie below or at all later upper endpoints. Include zero
as an initial lower endpoint. The conditions suffice because the running
maximum of the lower endpoints gives an admissible enclosed mass.
Each inequality is linear in t. Intersect all bounds on t before
bisecting in e. The output retains an explicit feasible profile, a
limiting pair of radii and the minimum e in km/s or multiples of the
reported ring errors. A null first radius denotes the mass floor.

The [synthetic tests](../../tools/test_rar_pilot_mass.py) compare
the interval calculation with independent linear programs using separate
nonnegative shell masses. The [Grammar job](../../tools/rar_pilot_mass.sbatch)
reads committed tables only. No result from the new job is included in
the earlier shape measurements. The minimum correction carries no joint
confidence level. A feasible mass sequence need not follow a cosmological
halo population or admit a stable phase-space distribution. Warps,
pressure support and correlated errors remain separate uncertainties.

### Contribution from the baryonic speed floor

For the deprojected pilot tables, relaxing mass ordering allows any
speed at least sqrt(t) b at each ring. The smallest common t in the
geometry range minimizes every floor simultaneously. The relaxed optimum
is max over rings of max(0, sqrt(t_min) b − V) / s. We report the value
as independent_ring_minimum and subtract it from the ordered minimum
to obtain ordering_cost in the same units. A high baryonic speed alone
can require a velocity correction even for a single ring. The subtraction
isolates the extra maximum correction imposed by radial ordering. The
[corresponding angular test](../ngc1744_hi_1737671/README.md#separating-angular-mismatch-from-radial-mass-ordering)
also retains a shared systemic velocity and all sightlines on each ring.

## Conditional calibration of local residual searches

A separate Grammar mode uses the local designs from the archived comparison.
The command takes the full revision and the scan argument.

    sbatch --parsable provenance/tools/ngc2403_joint_shape.sbatch REV scan

For each covariance, keep the four joint 2 and 4 kpc designs and the individual
unshifted bins. Individual bins use nominal haloes only. Exclude the global
shape projection. For each design and template pair, form the unit vector
along the whitened QUMOND minus NFW prediction. Skip distances at or below
1e-11. Project the whitened residual from a specified null curve onto every
retained direction, including directions from other templates. Positive
scores point along the template difference even when the null curve differs
from both templates. A peak alone cannot identify the preferred gravity law.

For each of 100000 realizations, draw one Gaussian vector on the 64 rings
and apply every filter to the same noise. The maximum absolute score
preserves shared rings and duplicated directions. The simulated maximum
has the same null distribution for every specified mean at fixed covariance.
The single_tail column ignores selection. The scan_tail column counts
maxima at least as large as the observed maximum, adding one to numerator
and denominator. The minimum reportable tail is 1/100001.
The family_tail column uses the largest corrected tail over the four QUMOND
or 36 NFW null curves separately. A rejection requires disagreement with
every member of the respective finite grid. No prior weights enter.

The three covariance scenarios remain separate. Keep the velocity-derived
log errors fixed within each scenario. Calibration covers only the listed
filters under the assumed Gaussian errors. Prior pilot choices, distance,
disc geometry, correlated baryonic uncertainties and alternative halo
families remain outside the search. The calculation assesses model
adequacy along selected directions on a pilot galaxy. Independent galaxies
are still needed for confirmation.

## How far inward must a velocity correction extend?

The warp mode of ngc2403_joint_shape.sbatch uses the same two archived
tables. Supply the full commit followed by warp. The calculation fixes
ring membership, baryonic fields, the selected halo and the log-error
covariance. A single free coefficient along QUMOND minus NFW allows
extrapolation for a conservative bound. The coefficient has no dynamical
interpretation.

For changes restricted to R >= 12 kpc, minimize the squared whitened
residual after allowing a global intercept and log-radius slope. Free
outer offsets give exactly the inner fit with the marginal covariance
of the inner 46 rings. The code verifies both solutions. The binned
variant removes a separate intercept and slope in each 4 kpc interval
and keeps all cross-interval correlations. With independent errors
the nominal binned residuals must reproduce 95.0584 and 95.5952 at
M/L of 0.5 and 0.7 from the archived three inner bins.

For a separate all-ring sensitivity calculation take a reference
inclination of 63 degrees and hold projected major-axis speeds fixed.
A per-ring angular tolerance a gives a log-acceleration interval with
half-width log10[sin(min(90,63+a))/sin(63-a)] in degrees. Its midpoint
is common to all rings and disappears with the free intercept.
For projected residual y and projection T the code brackets the smallest
half-width h allowing ||y+Tx|| <= sqrt(60) with every |x_i| <= h.
A feasible x gives an upper bound. Every unit vector u gives a lower
bound through u.y - h ||T^T u||_1 <= ||y+Tx||. The bracket closes
to 1e-9 dex before inversion to degrees. The target 60 is the manuscript
reference for one additional fitted pattern. It is not a chi-square
expectation for 64 free offsets. The allowed inclinations need not form
a smooth or physically possible warp. The calculation cannot infer
a measured warp or account for changes to radii or mass maps.
