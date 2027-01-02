# G451 gas peaks from redshift 39 to 29

The [earlier measurement](../g451_plane_scan_1924027/measured/) found
opposite signs for the two radial accelerations at the ΛCDM gas peak in
every sampled plane at 8, 12 and 16 proper kpc. A peak can move between
outputs or switch to a different clump. A change in the force at the
new peak can therefore reflect both time evolution and the choice of
centre. We will test the earlier result at redshift 29 and separate
the two contributions. The peak of gas with tracer fraction above one
half includes the buffer. The calculation follows coordinates, without
assuming continuity of any clump.

Grammar [job 1924401](submission.txt) follows the [paired analysis
1924292](../g451_z29_transfer_1924292/). The stored batch script
matched [the submitted script](../../tools/g451_crossed_sites.sbatch).
The [preflight](preflight.json) tested resources without the dependency.
The estimated start in the preflight cannot date the measurement.
The request covers two CPUs, 10 GiB and 15 minutes. No new snapshots
or backups are scheduled. The [eleven checks](validation.txt) used
synthetic data. No redshift 29 result is implied by the submission.

## Measurement specified before the paired output

At each model's peak, let D be the difference between ΛCDM and QUMOND
in the median inward peculiar acceleration relative to the centre.
Both fields use the same centre, proper radius and plane. The first
index in D denotes the field epoch and the second denotes the epoch
used to select the centre. Use index 0 for redshift 39 and 1 for 29.
The centre coordinates stay fixed in comoving units when changing
the field epoch. For each plane we compute

    epoch    = [(D10 − D00) + (D11 − D01)] / 2
    location = [(D01 − D00) + (D11 − D10)] / 2

The sum equals D11 − D00. The difference between the two estimates
of the effect of moving the centre, D11 − D10 − D01 + D00, measures
how strongly the result depends on the order of the changes. The
[code](../../tools/g451_crossed_sites.py) averages over common resolved
orientations. It reports the coverage separately. The sign fractions
and the fractions where one contribution dominates at all three
azimuth samplings use the full hemisphere. The two quadratures have
144 and 576 normals. The three entries in each mean correspond to
128 azimuths and the even and odd subsets of 64.

The test requires the archived redshift 39 medians, signs, resolution
masks and widths to agree with a fresh reading. It also checks the
64-ray medians at 8 proper kpc against both paired reports in the
local gas planes. Any stellar births, stars or sinks exclude the pair
from the gas-only test. The [separate stellar analysis](../g451_z29_transfer_1924292/)
continues independently. The ΛCDM field predates the next Poisson
solve. The test excludes homogeneous background acceleration and
cannot establish rotational support or isolate the gravity law at
fixed mass.
