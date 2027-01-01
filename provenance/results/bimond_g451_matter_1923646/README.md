# Linear gravitational evolution of both G451 matter components

The [earlier tracer test](../bimond_g451_tracks_1923393/) takes the force
from an evolving scalar solution. The [matter update](../../../patch/lagRamses/bimond_shared.f90)
uses the same four equations on the common dust background. At every
Runge–Kutta stage the instantaneous displacements and momenta determine
the force. No independent metric trajectory drives the integration.

## State and force

Write the unit-box longitudinal displacement as x and the code drift
as v. The four stored amplitudes are the means of x and v across the
sectors, the ordinary minus twin displacement, and the relative
canonical momentum W divided by box length L. With wavenumber k the
relative count is D = −k L Δx. Relative drift is m W/L with
m = (2Λ − ρ)/(2Λ + ρ). At m = 0 the relative drift cannot determine W.
The state therefore carries W/L through a change of sign of m.

In the ordinary volume coordinates the mean displacement obeys
L x̄ = 2 k Ψ/(ρ a²) − C/(2 k). Solving for Ψ at the current stage fixes
the mean acceleration. The relative lapse fixes the derivative of W.
The two displacement derivatives use the mean and relative drift.
The clock and the cosmological constraint singularity check are shared
with the metric formulation. The public routine
`bimond_shared_matter` uses the same calling convention as
`bimond_shared_mode` with the matter state in place of the metric state.
Both return displacement, drift and acceleration for each sector.

## Tests and limits

The [13 tests](tests.txt) include all four basis directions, a sign
change of mobility, agreement after splitting a time interval and
an unchanged state on rejection. A trial with 512 steps missed the
accuracy target near the mobility crossing. For the relative inputs
the regression now requires error reductions by factors of 12 to 20
on each doubling from 512 through 4,096 steps. The endpoint comparison
uses an 8,192-step metric reference and the original tolerances.

The [synthetic calculation](synthetic.json) used modes (1,0,0),
(0,1,0) and (0,0,8) with Fourier coefficients i, 1 and −0.75.
We used equal final count responses of 10⁻¹⁴ per unit noise on the
regular common and relative branches. The initial displacements and
drifts per unit noise became indistinguishable between sectors when
rounded individually to binary64. Keeping the difference separately
gave a maximum relative RMS error of 7.87 × 10⁻⁹ over the six output
channels at 131,072 steps.

Grammar job 1923646 uses the [G451 noise](../g451_l13_ic_pair_1912083/noise.sha256)
and [lagCAMB functions](https://github.com/kjhan0606/lagCAMB/tree/8e56d4aeeb3d81ea3cdcc10e115ed8f3f8c1f23e/camb).
Two workers evaluate the independent shells. The [comparison](../../../tests/bimond/music_matter.py)
weights the transfer amplitudes by the 1,054 complex harmonics of the
base grid out to eight cycles per box. The rounding test concerns unit
transfer functions before applying the noise coefficients.
The job writes compact results under
`/gpfs/kjhan/RAR_QUMOND/analysis/bimond_g451_matter_1923646`.
The [completed integration](grammar/comparison.json) has a maximum
relative RMS error across the six transfer channels of 2.20 × 10⁻⁵,
1.38 × 10⁻⁶ and 8.66 × 10⁻⁸ at 32,768, 65,536 and 131,072 steps,
respectively. Each doubling reduced the errors by factors of 15.91
to 15.97 across the six fields and both relative state variables.
All 1,054 harmonics have indistinguishable initial displacement and
drift between sectors when rounded separately. The [analytic mesh
test](../bimond_g451_dust_grid_1923738/) uses the same base noise,
times and regular modes. The mesh test includes the spatial projection
and reports a separate error measure.

Check the compact records with `sha256sum -c bundle.sha256`.
Run `python3 -IsB verify.py` in this repository to verify convergence
and the original source digests from the recorded Git revision.

The adopted endpoint normalization tests numerical precision only.
No primordial spectrum follows from the chosen ratio of the regular
solutions. The implementation covers longitudinal linear dust on
coincident backgrounds. Nonlinear particle deposition, gas pressure,
adaptive gravity and feedback remain outside the calculation.
