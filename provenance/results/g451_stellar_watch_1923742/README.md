# G451 at redshift 39

Neither zoom has formed a star. Both models have zero stellar births, active stellar particles
and sinks. No gas cell passes the density cut for star formation. Job 1923742 checked the
two native checkpoints against the writers' SHA-256 records and counted the particles again.
It found no stellar frame in which to measure a galaxy rotation curve or a radial acceleration
relation. Both [the earlier replay](../g451_stellar_watch_1923728/) and this production check
report the absence of stars explicitly.

## Gas motion around the two density peaks

We use the peak of the tagged gas in each run. The mean proper radial speed includes the
Hubble flow. The ratio below divides that speed by H(z)R in the corresponding model.
The mean azimuthal velocities are signed and refer to each peak's own gas angular momentum
axis. The two axes need not agree.

| Proper R (kpc) | ΛCDM radial / H(z)R | QUMOND radial / H(z)R | ΛCDM azimuthal (km/s) | QUMOND azimuthal (km/s) |
|---:|---:|---:|---:|---:|
| 1 | 0.645 | 1.009 | 0.02034 | −0.00036 |
| 2 | 0.716 | 1.011 | 0.03594 | −0.00158 |
| 4 | 0.798 | 1.010 | 0.00076 | 0.00059 |
| 8 | 0.852 | 1.010 | 0.36592 | −0.00212 |

At all four radii the mean gas motion is outward. Gas expands more slowly than the
local Hubble flow in ΛCDM and slightly faster in QUMOND. Even at the largest measured
ratio, the magnitude of the mean azimuthal velocity is below 0.56 per cent of the radial
rms speed in ΛCDM and below 0.021 per cent in QUMOND. Neither model has a resolved
interval of rotational support. The 0.25 and 0.5 kpc rings fail the QUMOND resolution
test. All six rings and the flags are recorded in [verified.txt](verified.txt).

## Gas density and time

The star formation prescription uses a hydrogen mass fraction of 0.76. Within the tagged
part of the initial G451 region, the peak hydrogen number densities are 0.03866 and
0.01222 per cubic centimetre in ΛCDM and QUMOND. The QUMOND maximum over the full box
lies outside the region at 0.02596 per cubic centimetre. The density cut is 2.464 per
cubic centimetre. The global maxima reach only 1.57 and 1.05 per cent of that cut.
The separately evolved hydrogen field in the writer summaries gives slightly different
values. Its tagged peak densities are 0.03867 and 0.01224 per cubic centimetre.

The tagged gas masses agree to within 0.22 per cent. Since the initial redshift of 99,
50.91 Myr have elapsed in ΛCDM and 128.69 Myr in baryon-only QUMOND. These simulations
change the expansion history, matter content and force law together. The peaks can also
lie at different positions. This comparison cannot isolate the effect of modified gravity.

## Next output

The paired analysis 1923299 finished successfully at 07:25 KST on 2 January 2027.
Its controller registered ΛCDM job 1923828 and reused QUMOND job 1913546. Job 1923829
requires both outputs at redshift 29. The [registration](registration.txt) shows that job
1923832 follows that comparison. The continuation requests one new output per model.
This measurement produced no snapshots or backups.

The last four and twelve full ΛCDM steps give 6.58 and 6.60 hours from launch, including
the measured overhead in [plan.json](plan.json). The [QUMOND estimate](live_q.json) uses
the running calculation. Slurm start estimates in the registration are provisional.

## Reproduction

Run `sha256sum --strict -c bundle.sha256` and `python3 -IsB verify.py | cmp - verified.txt`
from this directory. The verification uses only the copied receipts, counts and ring tables.
The original manifests refer to files on Grammar. The two input snapshots remain on GPFS.
