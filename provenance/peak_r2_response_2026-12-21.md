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
