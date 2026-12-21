# How much does the change in gravity affect the early gas flow?

## Experiment

The [first comparison](peak_r2_early_2026-12-21.md) showed that most
of the initial difference in gas density and velocity was still
present at a = 0.01007596192292711. We introduce a third evolution
of the same initial gas as the QUMOND run. All measurements here
use fixed comoving positions at one early epoch. No disc has formed.

- Q denotes QUMOND with the baryon-only GR seed and a Λ background.
- N denotes the Newtonian control with the same baryons and background.
- L denotes ΛCDM with its own initial fields, expansion and CDM.

Grammar 1799762 used revision 5c97b2d7 with 16 MPI tasks, 16 GiB per
task and a two-hour limit. The [runner](tools/peak_r2_early.sh) verified
the executable against Q, checked the same initial files on L8 through
L11, and required the sole namelist change to be use_mond = false.
The binary requires MOND for sequential black hole seeding, so N
also disabled that switch. Both audits require zero stars and sinks.
These runs include gas cooling, heating and the stellar and AGN
settings. Dust and radiative transfer are off.

The audited input was
`/gpfs/kjhan/RAR_QUMOND/runs/peak_r2_early_n_NQWUuNKu/effective.nml`.
With noutput = 1, aout = 1.1 and tout = 10¹⁰⁰ the timed output
cannot trigger. The step interval foutput = 8 writes the only
HDF5 snapshot at step eight before termination at nine. The
backup interval is 10⁹. We expected 5.2 GB for one output with
a 20 GiB allowance and 86.9 TB free.

## Comparison

Follow the [wide plan](peak_r2_response_plan_2026-12-21.md) and
the [second location](peak_qpp_response_plan_2026-12-21.md).
Subtract each mean field over the aperture using volume weights.
For peculiar velocity let I = (aᵢ/a)(Qᵢ − Lᵢ), where i denotes
initial values. For the density contrast use I = Qᵢ − Lᵢ.
For the output acceleration set I = 0. Define

- D = Q − L − I, the difference after subtracting the reference
- G = Q − N, the response to the change in the force law
- B = N − L − I, the remaining difference

The [analysis](tools/peak_r2_response.py) tests D = G + B in
squared norm, including 2⟨G · B⟩. The signed projection
⟨G · D⟩/⟨D · D⟩ can be negative or exceed one. It is not a
probability. B combines several effects, including the CDM and
the different histories. G includes the dynamical response of the
gas and is not a comparison of forces on one frozen mass field.

## Compact pilot at (244, 168, 81)

[Grammar 1799782](results/peak_qpp_response_1799782/summary.json)
at 7dc92618 compared the [Q](results/peak_qpp_early_q_1790529/),
[N](results/peak_qpp_early_n_1790597/) and
[L](results/peak_qpp_early_l_1790530/) outputs in the 33 parent
cells within two grid intervals. Each of the 8,650,752 L14 addresses
occurs once in each calculation. The [code](tools/peak_qpp_response.py)
also averaged groups of 512 fine cells, leaving 16,896 positions
at the same sampling as the inner aperture of the wide experiment.
Those averages reproduce the initial L11 density contrast and
velocity components to within 2.4 × 10⁻⁶ in relative rms.

| Measurement | Native, 91.13 pc | Averaged, 729.05 pc |
|---|---:|---:|
| Rms acceleration of Q divided by that of N | 11.3285 | 11.3285 |
| Rms acceleration difference G (m/s²) | 3.358 × 10⁻¹³ | 3.356 × 10⁻¹³ |
| Rms velocity difference Q − L (km/s) | 8.4574 | 8.4223 |
| Rms velocity residual D (km/s) | 0.11989 | 0.11762 |
| Rms velocity response G (km/s) | 0.005249 | 0.005245 |
| Rms remaining velocity difference B (km/s) | 0.12254 | 0.12031 |
| Signed projection of G on D | −0.0214 | −0.0222 |

A large ratio of accelerations does not imply a large accumulated
change in velocity in this interval. The response partly cancels B
in this pilot. The rms velocity response changes by less than 0.1
per cent under averaging. This test uses one evolved mesh at one
site. It tests spatial averaging and does not measure convergence.

## Wide zoom at (15, 226, 88)

[The Newtonian control](results/peak_r2_early_n_1799762/summary.json)
completed in 9 min 22 s. It wrote a single snapshot of 5,176,926,800
bytes. The [audit](tools/peak_dual_newton.py) found no iteration of
the phantom-density solve, a maximum relative Poisson residual of
9.95 × 10⁻¹⁰ or less, and positive density and internal energy.
Both Q and N reached a = 0.01007596192292711 at step eight with
23,033,137 leaf cells. Their rms accelerations over the entire box
were 6.4122 × 10⁻⁷ and 7.0279 × 10⁻⁸ in code units. The ratios
below refer instead to the fields after removing the local means.

[Grammar 1799776](results/peak_r2_response_1799776/summary.json)
ran at 67e83340. The radii are in L8 cell widths. Within each
aperture we compare the same L11 positions across all three runs.
The table gives rms peculiar velocity differences in km/s and the
dimensionless signed projection. The last column removes a separate
mean from each parent cell before taking the rms of G.

| Radius | Positions | Q − L | D | G | B | Projection | G within parents |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 16,896 | 11.40301 | 0.131969 | 0.020850 | 0.136719 | −0.02416 | 0.006346 |
| 4 | 131,584 | 15.11790 | 0.175754 | 0.036893 | 0.180700 | −0.00650 | 0.005761 |
| 12 | 3,662,336 | 24.49442 | 0.269058 | 0.078554 | 0.298550 | −0.07300 | 0.004043 |

![Velocity differences over each aperture and within parent cells](results/peak_r2_flow_plot_1799794/velocities.png)

[Figure PDF](results/peak_r2_flow_plot_1799794/velocities.pdf)
from Grammar 1799794 at 1bd26c5f. The left panel removes the mean
of each aperture. The right panel measures variations within L8 cells.

The rms acceleration ratios Q/N decrease from 24.96 to 23.22 and
17.07 as the radius increases. The rms differences in acceleration
are 1.334, 2.361 and 5.026 × 10⁻¹² m/s², respectively. Multiplying
the final acceleration difference by the elapsed proper time of
1.56645 × 10¹³ s reproduces the Q − N velocity response to a relative
rms error of 0.22 to 0.25 per cent. This check covers eight steps.

## Interpretation

The initial velocity fields account for most of the difference between
Q and L at this epoch. At radius 12 the rms drops from 24.494 to
0.269 km/s after subtracting the freely decaying initial velocity
difference. Changing the force law on the same baryons partly cancels
the remaining difference, reducing it from 0.299 to 0.269 km/s. The
rms change in density contrast between Q and N is only 2.21 × 10⁻⁷.

Removing the mean of each parent cell reduces the velocity response
from 78.55 to 4.04 m/s at radius 12. Most of the response therefore
reflects coherent motion across cells at this time. At radius two the
two sites give 20.85 and 5.25 m/s at common sampling. They share a
box and differ in location and mesh history. These measurements
cannot establish resolution convergence or population scatter.

A later comparison at the same expansion factor can test whether
the response grows within the parent cells. No rotation curve or
radial acceleration relation can yet be inferred from these gas flows.
