# Gas growth in two G451 initial conditions at fixed initial resolution

At the first common output (redshift 84.471), gas at G451 in the
[original runs](../g451_expansion_1884603/) expands at 0.96036 times
the Hubble rate in ΛCDM and 1.00056 times that rate in QUMOND.
At a second position chosen from a QUMOND parent, the corresponding
values are 1.00445 and 0.99391. Both measurements use spheres
of radius 0.391 comoving Mpc/h. Does this reversal in the order of
the two *normalized* rates survive the change in initial conditions?

The [new L12 integrations](../g451_l12_launch_audit_1914121_1914122/)
use the first five levels of the [enlarged hierarchy](../g451_l13_ic_pair_1912083/).
All level-8 white noise values agree between the two setups. Some
shorter waves differ. Over 8,253,440 initial cells in the G451 region,
the relative L2 change in gas density contrast was 0.11088 in
[ΛCDM](../g451_shared_ic_fields_1913664/) and 0.00001370 in
[QUMOND](../g451_shared_ic_fields_1913665/). Both experiments begin at
redshift 99 with maximum initial level 12 and allow further refinement.
The [separate resolution test](../g451_ic_resolution_1913906_1913926/)
compares levels 12 and 13 within the enlarged hierarchy.

## Results at redshift 84.471

The [completed comparison](comparison.json) finds the same ordering
in both setups at all three radii. Relative to each background, gas
expands faster in QUMOND at G451 and slower at the QUMOND peak.
At four base cells, the QUMOND minus ΛCDM difference in D changes
from +0.040197 to +0.040201 at G451 and from −0.010542 to −0.010542
at the other site to six decimals. In physical units the QUMOND
expansion rate is lower at both sites. The reversal depends on
normalizing each rate by its own cosmological background.

From redshift 99 to 84.471 the gas mass in the [2,015 fixed cells](gas.csv)
increased by 0.3456% in the original ΛCDM run and 0.3457% in the
new run. One cell changed the sign of its mass change. In both QUMOND
runs every cell lost gas and the total declined by 0.0138%. These
results test sensitivity to the two sets of inputs at level 12.
Convergence with level 13 remains open.

## Measurements

We use the same 2,015 [comoving base cells](../g451_region_history_1860287/)
in every calculation. Each starts with 4,096 level-12 cells. We sum
the initial gas density over those cells, then measure the gas mass
at the first common output by summing the volumes and masses of all
the leaves in each base cell. The analysis records the fractional
change in the total mass, and counts how often a cell gains or loses
mass in both calculations. It repeats the comparison in the 175
cells common to five estimates of the inner progenitor. The cell
counts describe one correlated volume. Gas can move across the
boundaries.

For each model we measure the instantaneous expansion of the gas
at the two positions. The radii are two, four and eight base cells.
We also measure it across the original set of 2,015 cells. With
positions and peculiar velocities relative to their mass-weighted
means, the normalized rate is

    D = 1 + Σ m (r · v) / [H(a) Σ m |r|²].

A value between zero and one describes expansion slower than the
background. Only a negative value indicates contraction. We also
report H(a) D in km/s/kpc because the two Hubble rates differ. We
compare QUMOND minus ΛCDM in each setup before subtracting those
two contrasts. We report whether the order at the two sites reverses
in both setups, separately for D and H(a) D. The component from the
six longest velocity modes uses the measured mass weights. It does
not predict an evolution with these modes removed.

The G451 position comes from a ΛCDM halo selected at redshift zero.
The second position is a gas density maximum in the uniform QUMOND
parent near redshift 49, outside the zoom. These choices introduce
selection effects and the native spatial resolution differs. Both
models use HLLC at this epoch. Within QUMOND the executable is
identical across setups, but the output clocks differ. For ΛCDM
the reader executable also changed. We cannot attribute a shift
uniquely to the initial density field. The two scenarios differ
in gravity, matter content, background expansion and initial
transfers. This test concerns the gas before galaxy formation.

## Execution

[Grammar job 1924880](admitted.txt) follows the successful completion
of 1914121 and 1914122. It has no dependent simulation. It reads
two new outputs and the initial fields, with the original measurements
taken from archived tables. It requests two CPUs, 8 GiB and ten minutes,
with a budget of 64 MiB for tables and logs and no snapshots or backups.
At registration it was waiting for the two integrations. The ID 1924876
in the [preflight](preflight.txt) was only a scheduler estimate.

The [analysis](../../tools/g451_l12_expansion.py) validates the common
origins and phases, the initial density statistics and the expansion
factors. The [submitted script](job.sbatch) also checks the actual
reader inputs, snapshot manifests and reference tables. The
[12 tests](suite.txt) include the [eight tests](staged.txt) repeated
in isolation. Check the local record with
`sha256sum --strict -c bundle.sha256`.
