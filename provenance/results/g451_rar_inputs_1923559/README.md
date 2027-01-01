# How far must the rotation curve extend for a local RAR comparison?

NGC 2403 covers one full interval of 0.25 dex in baryonic
acceleration within 8 proper kpc. With measurements through 20.87 kpc
the galaxy covers four intervals. A shorter rotation curve limits
the comparison at low acceleration even for the same galaxy. The
[figure](sparc_apertures.pdf) marks the smallest tested aperture
including NGC 2403 in each interval.

## Coverage in SPARC

We used the [identified SPARC sample](../g451_sparc_1919315/) with
a fractional speed error below 10%, inclination of at least 30 degrees,
and quality flag 1 or 2. The selection gives 2,694 measurements. We
adopted stellar mass-to-light ratios of 0.5 for the disc and 0.7
for the bulge at 3.6 micrometres. For each aperture we required a
continuous sequence of distinct radii from the original catalogue
with decreasing baryonic acceleration. Both observations bracketing
an interpolation must lie between 0.25 kpc and the outer radius.
We counted each galaxy once per interval, using the outermost
qualifying branch.

The table gives counts of galaxies. Each column spans 0.25 dex
and lists the lower bound in log10 of the baryonic acceleration
in m s⁻². Bold type indicates the first aperture including NGC 2403.
The [full table](coverage.tsv) includes the two lower intervals
from −12.50 to −12.00. No galaxy spans either interval under the
adopted cuts. Individual measurements can still lie in an interval.

| Outer radius (kpc) | −12.00 | −11.75 | −11.50 | −11.25 | −11.00 | −10.75 | −10.50 | −10.25 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 1 | 1 | 1 | 4 | 4 | 3 | 2 | 1 |
| 8 | 2 | 4 | 5 | 11 | 9 | 6 | **6** | 4 |
| 12 | 2 | 4 | 7 | 14 | 14 | **11** | 8 | 14 |
| 16 | 2 | 4 | 7 | 19 | **18** | 12 | 20 | 27 |
| 20.87 | 2 | 4 | 9 | **22** | 20 | 23 | 29 | 35 |

Only D564-8 and NGC 3741 cover the interval from −12.00 to −11.75
at the largest aperture. By comparison, 22 galaxies cover −11.25 to
−11.00. At the logarithmic midpoint of the latter interval the median
residual from the empirical RAR is +0.0024 dex. The lower panel gives
the median and the 16th and 84th percentiles across galaxies at each
midpoint. We interpolated the logarithm of observed acceleration
before subtracting the logarithm of the empirical prediction.
The spread describes the selected galaxies.

For the same interval 15 galaxies cover the full range at both disc
mass-to-light ratios of 0.5 and 0.7 along the same branch. The median change in residual at the midpoint is −0.0365 dex across
the 15 galaxies as the ratio rises from 0.5 to 0.7. At fixed baryonic
acceleration the sampled radii can change. The [original rows and branch selections](reference.json)
and [summary](summary.tsv) allow a separate comparison of the radial
change in residual within each galaxy.

## The numerical aperture in the original G451 zoom

The [particle census](apertures.json) uses a single ΛCDM snapshot
at redshift 48.982. We placed spheres at the ΛCDM gas density
maximum and at the coordinates of the QUMOND gas density maximum.
In both columns we report the share of enclosed CDM mass carried
by particles coarser than level 12 in the ΛCDM zoom. Values are
percentages. The QUMOND simulation contains no CDM.

| Radius (proper kpc) | ΛCDM peak | QUMOND peak coordinates |
| ---: | ---: | ---: |
| 4 | 0 | 0 |
| 8 | 0 | 3.975 |
| 12 | 0 | 15.697 |
| 16 | 0 | 23.796 |
| 20.87 | 1.552 | 30.677 |

The [earlier counts](../g451_overdensity_1911018/) agree at all
six radii through 8 kpc about each centre. At the ΛCDM peak we
found 3,278,482 fine particles and no coarse particle inside 16 kpc.
At 20.87 kpc we found 6,835,050 fine and 13,471 coarse particles.
The spheres include diffuse matter before disc formation. The
counts cannot establish the resolution of a galaxy at a later epoch.

The [joint measurement](../../tools/g451_joint_rar.py) must repeat
the census around the actual stellar centre at each resolution.
We compare the simulations over the common acceleration interval
supported by the measured curves. The descriptive grid above places
no additional cut on the simulations. A high-redshift simulated
disc and the local sample can differ in more than the gravity law.

## Reproduction

[Grammar job 1923559](accounting.psv) finished in 27 seconds on two
CPUs at [revision bb0ce25df](revision.txt). The [two readers](../../tools/g451_rar_inputs.sbatch)
ran concurrently without writing a simulation snapshot or backup.
The first attempt 1923531 completed the SPARC measurement but
passed a string to the snapshot unit reader. The [regression test](../../tools/test_g451_purity_replay.py)
reproduced the failure. We converted the path and verified the
physical unit file against the checkpoint. The four SPARC tables
agree byte for byte between runs. The earlier single-reader jobs
1919252 and 1919315 never started and were cancelled after verification.

The input and worker manifests refer to the original Grammar
directories under /gpfs/kjhan/RAR_QUMOND/analysis. The [independent
check](verify.py) tests the aperture counts, empirical residuals,
paired changes, and the earlier particle measurements. Run the
following commands from the archived directory.

```bash
set -eo pipefail
sha256sum --strict -c bundle.sha256
python3 -IsB verify.py | cmp - check.txt
python3 -IsB plot.py
```
