# Projecting the early zoom gas into velocity channels

The [analysis](../../tools/peak_gas_los.py) uses the actual L14
density, momentum and total gas energy in the same comoving window
as [the angular momentum test](../peak_spin_budget_1794099/). The
taper w = max(1 − r²/R², 0)³ has R = 32 cells. The function rejects
holes, repeated indices and untagged leaves. It checks the earlier
gas angular momentum at both times using total gas weights. The
spectral calculation then uses the neutral atomic hydrogen mass
inside that taper.

## Contents and units

The [unit conversion](../../../patch/cuRamses/units.f90) uses the
constants of the [cooling module](../../../patch/cuRamses/cooling_module.f90).
For each snapshot we read its own Fortran cooling table, including
the 161 density nodes, 101 temperature nodes, mean molecular weight
and six species. At every node we check hydrogen conservation,
electron balance and consistency with the mean molecular weight.
We interpolate the atomic and ionized hydrogen fractions and μ
linearly over log nH and log(T/μ). We reject extrapolation. The
gas uses equilibrium cooling with no self shielding, imposed
polytropic pressure or Jeans floor. The neutral fraction comes
from that table. These outputs do not evolve neutral hydrogen as a
separate fluid. They cannot establish the actual ionization history.

Each cell contributes a Gaussian in velocity with dispersion
√(kT/mH) and weight w nHI mH Δx³. We integrate each Gaussian across
the channel edges, compare the resulting column masses against
direct integration and convolve the maps with a normalized Gaussian
of standard deviation two sky pixels, padding by five standard
deviations. The result is neutral mass per channel. It omits
excitation, absorption, instrumental noise and radiative transfer.
It is not a prediction for the 21 cm brightness at these redshifts.

## What a single sightline can measure

Write Cᵢⱼ for the neutral-mass weighted covariance of physical
position xᵢ and velocity vⱼ. The specific angular momentum component
jₓ = Cᵧ𝓏 − C𝓏ᵧ requires views along z and y. A map viewed along z
can measure 2 Cᵧ𝓏. This equals jₓ **plus** Cᵧ𝓏 + C𝓏ᵧ. The second
term measures the symmetric part of the mixed moment. The same
identities hold for the other two cyclic permutations. The norms
below combine three components. No individual observer has these
three independent directions.

A synthetic rigid rotation and a potential flow have velocities
(0, −0.2 z, 0.2 y) and (0, 0.2 z, 0.2 y), respectively, in the
test coordinates. They produce identical spectra along z. The
second view separates the rotating state from the one with zero
angular momentum. For the zooms we subtract the neutral-mass
weighted bulk velocity. We also test adding H(a) x to every cell.
The expansion term adds a symmetric position covariance and cannot
alter j in the continuous velocity limit. The script checks this
cancellation for every snapshot.

At l_PP the cell width grows from 0.09113 to 0.10582 physical kpc.
The late estimates in [1794235](report.txt) below use peculiar
velocities. The error is the norm of the difference between the
three-component moment from the channel maps and the direct value.
All columns after the model are in kpc km/s.

| Model | Direct | Symmetric | Error at 0.25 km/s | Error at 4 km/s |
|---|---:|---:|---:|---:|
| QUMOND | 5.224e−10 | 0.01765 | 7.51e−18 | 1.72e−6 |
| Newtonian baryons | 3.974e−10 | 0.00744 | 3.33e−18 | 1.05e−7 |
| ΛCDM | 0.01326 | 1.12048 | 6.75e−16 | 0.10593 |

The [archive](spectra.npz) contains integrated spectra and the
zeroth and first spectral moment maps for the z view at the later
epoch. The velocity arrays give channel centres in km/s. The
integrated spectra give neutral mass per channel in solar masses.
For each pixel the mass times the velocity centroid is stored as
momentum. Divide by the mass only in nonempty pixels. The original
run manifests verify the hydrodynamic checkpoints. The sidecar
cooling tables were hashed at analysis time and checked again after
the calculation. Their hashes are in [tables.sha256](tables.sha256).

## Dependence on the channel centres

[1794252](../peak_gas_los_1794252/phase.txt) reproduced the first
report and tested four channel spacings. For a Gaussian line of
width σ centred at velocity v and channels of width d with origin
δ, the rounding bias of the mean is

    Σ (−1)^k d/(πk) sin[2πk(v−δ)/d] exp[−2π²k²σ²/d²],  k ≥ 1.

The [series](../../tools/peak_line_phase.py) follows from the Fourier
coefficients of rounding to the nearest channel centre. We apply it
before combining the velocity-position moments. We compare the
zero-offset result against direct channel integration at d = 0.25
and 4 km/s. The rms over δ uses either one shared offset across all
views or independent offsets per view. Zero in the series table
means the bound on the entire velocity tail fell below 10⁻²⁰ km/s.

The rms errors below use the shared offset on the later peculiar
velocity fields. All entries are in kpc km/s. The
[second site](../peak_gas_los_1794250/phase.txt) has the same
window about its own registered position.

| Site | Model | Direct j magnitude | Error at 1 km/s | At 2 km/s | At 4 km/s |
|---|---|---:|---:|---:|---:|
| l_PP | QUMOND | 5.22e−10 | 9.38e−14 | 1.17e−7 | 1.49e−6 |
| l_PP | Newtonian baryons | 3.97e−10 | 6.71e−15 | 1.10e−8 | 2.16e−7 |
| l_PP | ΛCDM | 0.01326 | 8.72e−12 | 0.000342 | 0.0902 |
| q_PP | QUMOND | 9.24e−10 | 4.57e−14 | 6.12e−8 | 9.39e−7 |
| q_PP | Newtonian baryons | 5.81e−11 | 3.68e−15 | 8.69e−9 | 2.03e−7 |

At 4 km/s independent offsets increase the l_PP QUMOND rms error
to 0.00489. The two views no longer benefit from the same rounding
of nearly equal contributions. The gas has thermal widths near
1 km/s at the late epoch. These results cannot determine the
required channel width for an evolved galaxy.

## Expansion across a finite cell

Use the [corrected profiles](../peak_line_plot_1794286/profiles.pdf)
and [corrected data](../peak_gas_los_1794280/) for l_PP with expansion.
The earlier [figure](../peak_line_plot_1794269/profiles.pdf) used
only the expansion velocity at each cell centre. The comparison
tables above use peculiar velocity and are unaffected. At q_PP we
use the peculiar field only.

For a leaf of physical width Δx with constant internal state, expansion
contributes a uniform velocity interval of width W = H(a) Δx along
the sightline. We integrated the Gaussian over this interval and
checked the cumulative distribution against 32-point quadrature.
The Fourier coefficient at harmonic k in the rounding formula
acquires the factor sinc(kW/d), using sinc(x) = sin(πx)/(πx).
The projection holds the taper and peculiar velocity at their cell
values. The original and corrected jobs use the same snapshots.

At z = 84.47 the ΛCDM interval is 3.16698 km/s. In the fine channels
the modulus of the normalized Fourier coefficient of the z spectrum
at frequency 1/W fell from 0.005660 to 9.78e−17. All three models
gained W²/12 in the velocity variance as expected. The
[check](../peak_line_plot_1794286/report.txt) compares the full
profiles with the earlier version and verifies each mass integral
and first moment. With 4 km/s channels centred on the bulk velocity,
the ΛCDM error in j with expansion decreased from 0.001245 to
0.0003043 kpc km/s.

With 0.25 km/s channels the projected peculiar velocity dispersions
including thermal broadening are 1.02232 km/s in QUMOND, 1.02225
in Newtonian baryons and 1.85829 in ΛCDM. With expansion they are
12.13724, 12.13705 and 29.23229 km/s. The baryon-only expansion
rate differs from that of ΛCDM. The H I weights, initial conditions,
bulk subtraction and aperture all affect this comparison. At this
early epoch the result tests the analysis of the gas velocity field.
It does not measure circular speeds or establish an RAR.
