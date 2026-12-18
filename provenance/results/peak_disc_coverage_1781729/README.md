# Disc selection during cosmological QUMOND regridding

Grammar build 1781639 used cb20ef3f with 19 variables and wide Morton
keys. The build passed both fixed epoch suites and the birth tests.
It predates the contiguous temporary change a5102c7e. Runs 1781704
and 1781723 used the same binary and L3 gas IC from 1747147 at z=49.
Both advanced four steps with cooling and composite QUMOND. There
were no snapshots or backups. Job 1781704 started despite a requested
hold before manual release. The second script also requires an audit
file and uses an explicit delayed start.

The test places a cylinder across two periodic boundaries in a gas box.
Its radius is 45 proper kpc and its half-height is 5 proper kpc. The
normal is (2,3,6)/7. The gas does not represent a formed disc. The
mass threshold is disabled. Each pair starts with identical leaf tables.
The auditor located 720 azimuths at 46 radii and three heights in the
last published field using the header spacing and source scale factor.

| Extra collapse levels | Selection | Final leaves | Level at all 99,360 samples |
|---|---|---:|---|
| 0 | off | 512 | 3 |
| 0 | on | 1464 | 4 |
| 2 | off | 512 | 3 |
| 2 | on | 5979 | 5 |

The default cooling holdback permits splitting the finest IC level
but blocks splitting its children at this epoch. Setting nlevel_collapse
to 2 permits both requested splits. For a target L21 starting at L14,
the onset and holdback must be evaluated together. Do not carry this
early activation over to production. The final L5 spacing is about
10 proper kpc. This test checks actual AMR coverage at low resolution.

Final integrated gas mass agrees across cases within 1.2e-15 in code
units. The reported econs is -0.139 in both 1781723 runs with cooling.
No energy closure or force accuracy claim follows from this check.
The next comparison needs the collisionless component in the standard
model and independent force and disc coverage tests after galaxy formation.
