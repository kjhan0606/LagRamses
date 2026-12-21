# How far away did the gas at the QUMOND peak originate?

At z ≃ 9, [70.54% and 49.20%](results/origin_budget_1800993/tracer.csv)
of the gas within final radii two and four around (15,226,88) started
within radius 12. Radii are in cells of the periodic 256³ parent in
a 100 comoving Mpc/h box. Test an initial sphere of radius 24, or
9.375 comoving Mpc/h. Doubling the first radius provides a bracket
if its coverage reaches 90%. It does not presume a spherical
source region or locate the smallest adequate radius. If coverage
still falls short, a centred sphere of radius 24 is insufficient.

The validated transport wrapper requires NVAR=18. In this build
the elemental abundances and the other source fields leave one
free passive density, slot 18. Tag it with the cumulative radial
cut. Combining the result with the completed radius-12 run
measures the shell contribution over 12 < r ≤ 24. The independent
[−z tag](peak_exterior_directions_2026-12-21.md) measures a sector
at all radii beyond 12. One cannot multiply those two marginal
fractions to infer the gas in their intersection.

## Effective runs

- Two-step check: `/gpfs/kjhan/RAR_QUMOND/runs/peak_tag9_q_tYvq2BUr/effective.nml`.
  Start at z = 99. With noutput=1 and aout=1.1, the scheduled dump
  lies outside the run. No snapshots or backups. Budget 2 GiB.
- QUMOND parent: `/gpfs/kjhan/RAR_QUMOND/runs/peak_origin9_q_ewRyPhgl/effective.nml`.
  Integrate to a = 0.1 with at most 1,500 steps. One scheduled
  snapshot at z = 9, about 3.4 GiB. Budget 10 GiB including the
  output and the 67 MB initial tag. Both decks set tout=10¹⁰⁰
  and foutput=fbackup=10⁹. Available space was 73.62 TB.

Both runs use the original executables, gas initial conditions,
periodic grid and phenomenological QUMOND background with Ωm = Ωb.
The input perturbations use the GR transfer. Compare the decks
byte for byte with the two-step and full untagged controls. No zoom
refinement is used. L8 stays uniform and L9 stays empty. The composite
field solver uses FFT preconditioning and aborts on nonconvergence.
Use the original HLLC fluxes, γ = 5/3, cooling and the Haardt–Madau
background. The primordial gas has zero initial metals. The run
enables the same star-formation and enrichment channels, with sinks,
AGN, dust and radiation transport off. These parent diagnostics
precede production galaxy simulations.

The native input reader and two-step inventory must reproduce the
initial tagged gas mass and conserve it. Require agreement with the
unmarked force, gas mass and energy diagnostics. Recreate the full
tag from the inputs before the parent starts and compare it byte for
byte with the short run. The endpoint check measures deviations
from the unmarked hydrodynamic solution, total tag mass and any
local excursions outside physical bounds. A direction-independent
radial measurement can proceed while the −z parent runs.

## Initial test and interpretation

[Grammar 1801209](results/peak_tag9_q_1801209/summary.json) finished in
66 seconds. The periodic sphere includes 57,777 initial cells. The
maximum relative change in its tagged mass over the two steps is
1.08 × 10⁻¹⁴. The initial mass agrees with the density integral to
2.43 × 10⁻⁸ relative. The logged gas mass, energy and final rms
acceleration agree with the unmarked control to the printed precision.
The check wrote no snapshot. Job 1801210 uses the same label for
the full parent after the successful check, both at revision 7052b361.

Covering every selected parent cell uniformly would require 29,581,824
L11 sites, 236,654,592 L12 sites or 15,145,893,888 L14 sites, before
buffers. These counts describe a candidate sphere. They do not imply
that the whole volume must be refined to L14 or that the target will
contain those cells. The endpoint measurement selects the next volume.

[At the endpoint](tools/peak_radial_capture.py), read the two tagged
gas densities and total densities by their absolute grid coordinates.
Reproduce each run's reported enclosed gas mass and tag fraction
before comparing them. Use the radius-12 run's final gas mass as the
common weight, and report the larger sphere's own-weight result,
the gas mass difference, and the mass with a negative shell estimate.

The fractionally tagged directional candidate contains the whole radius-12 sphere
and the part of the outer −z sector within radius 24. Within a final
cell let A, B and C denote the mass fractions tagged by radius 12,
radius 24 and the exterior −z sector. The mass fraction of the
candidate lies between A + max(0, B + C − 1) and min(B, A + C).
These bounds follow from nesting and disjointness of the initial
regions. They require the separate runs to estimate fractions of
the same final gas. Compute bounds cell by cell and average with
the common gas weights. Where the marginals are incompatible,
allow the whole unit interval and report the affected gas mass.
Repeat with absolute allowances of 0, 0.0001 and 0.001 per marginal
to show sensitivity. The allowances represent assumed numerical
tolerances and carry no statistical confidence level. The separate
parents and tracer diffusion still limit the inference. A lower
bound above 90% supports the candidate under those assumptions;
an upper bound below 90% rules out that fractional selection. An interval that straddles
90% calls for a direct tag of the intersection if it affects the
choice of zoom.

The −z tracer divides ties among axes. A physical zoom includes or
excludes whole parent cells. For an inclusive cone, the split-tag
lower bound still applies. Raise its upper bound by at most the
initial gas mass in the unassigned portion of the tied shell cells
divided by the final aperture gas mass. For a strict cone, subtract
the assigned portion from the lower bound and keep the split upper
bound. Cap results at the physical endpoints. This conservative
conversion lets all of the relevant tie mass arrive in the same
aperture and assumes conservative transport on the measured parent
flow. [The mask calculation](tools/peak_hard_cone.py) reads the three
actual IC labels and checks the two complete spheres independently.

[Job 1801222](results/peak_radial_capture_1801222/summary.json)
reproduced the radius-12 measurement directly from the saved scalar
and gas density. To reach 90%, the additional region must supply
19.46% or 40.80% of the **total final aperture gas**, at final
radii two and four respectively. Jobs 1801223 and 1801224 measure
the radial shell and the joint directional bounds after their
parent calculations succeed.

[Grammar 1801234](results/peak_hard_cone_1801234/summary.json)
counted 15,225 parent cells in the strict directional candidate and
15,965 in the inclusive one. The inclusive choice uses 27.63% of the
57,777 cells in the full radius-24 sphere. At L12 it would need
65,392,640 initial fine sites before mesh buffers, compared with
236,654,592 for the sphere. At L14 the counts would be 4,185,128,960
and 15,145,893,888. No high-resolution realization was generated.
If all of the unassigned share of the 740 boundary cells reached
the measured final aperture, including them could add at most
11.88 percentage points at radius two or 5.31 points at radius
four to the split-tag estimate. These are mass-budget ceilings.
Job 1801235 combines them with the final marginal measurements.
