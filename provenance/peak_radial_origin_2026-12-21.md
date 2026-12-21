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
