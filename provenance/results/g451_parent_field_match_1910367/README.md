# G451 hydro controls after the cold-gas failure

Grammar job 1910367 compared the four baryon fields on the
\(256^3\) base meshes of the G434 parent and G451 QUMOND zoom.
We applied the registered periodic shift of \((-60,-21,46)\)
cells in \(x,y,z\) to the G434 fields. The relative rms
difference is \(4.39\times10^{-6}\) for the density contrast
and \(6.48\times10^{-4}\) to \(8.06\times10^{-4}\) for the
three peculiar velocity components. The comparison checks the
large-scale initial states. Matching the later failure to the
same gas parcel requires spatial information from the failure
logs.

The G434 parent supplies a relevant prior LLF recovery because
the base-grid flows start from nearly the same fields. The G451 zoom adds refinement.
The new run must cross the failure interval with positive
internal energy.
See the [G434 recovery trials](../g434_parent_transport_recovery_1767289_1767318/README.md)
and the [G451 failure and restart](../g451_recovery_overlap_1910320/README.md).

## Astra 6.3 review and decision

The mixed-solver G451 pair tests whether the zooms can evolve
with cooling and stellar and AGN source terms enabled. Draw
conclusions about gas transport while both outputs lack stars.
Pressure support, a stable rotation signal, and the local
resolution then determine the radii available for an RAR.

Astra 6.3 recommended a matched LLF Lambda CDM calculation
from the same \(z=48.982\) snapshot as the existing HLLC
Lambda CDM run. Starting the control before collapse allows
the change in gas entropy and assembly to accumulate through
the same interval. Run both Lambda CDM branches with the same
eight-rank layout and executable. Change only the flux and
velocity slope setting. The QUMOND repair also uses LLF with
the sound-speed slope limit. In the G434 reference experiment,
HLLC with ordinary minmod slopes and LLF with the sound-speed
bound gave thermal errors of about \(-21.5\%\) and \(+25.9\%\)
on the original mesh. Eightfold spatial refinement with eight
time steps lowered the errors to about \(-0.33\%\) and
\(+0.49\%\) in the same experiment. The figures describe the
[constructed G434 expansion case](../g434_exact_1795359/fixed.csv).
Local errors in G451 require separate measurements.

Let \(Q_{\rm LLF}\), \(L_{\rm LLF}\), and \(L_{\rm HLLC}\) denote
an observable at the same output redshift. The term
\(L_{\rm LLF}-L_{\rm HLLC}\) measures the Lambda CDM response
to the flux and slope change. The matched contrast is
\(Q_{\rm LLF}-L_{\rm LLF}\). Both cosmological runs also
include their own transfer functions and expansion histories.
The failed HLLC QUMOND branch supplies results only before
the target output. Compare the gas mass in the original
2,015 cells, peak tagged density, expansion in the fixed
aperture, and stellar counts. An ordering between
cosmologies needs to survive the solver change over the
relevant numerical uncertainty.

If the LLF recovery stops with another negative-energy leaf,
record the first affected coordinates, face fluxes, gravity
work and internal energy before cooling. Use the ledger to
select the next correction and check the stencil at finer
spacing. Preserve the positivity checks and track any change
to the conservative energy equation before applying a
replacement to a zoom.

## Slurm dependencies

Job 1910379 checks two Lambda CDM steps with the matched flux
and writes compact diagnostics with no new snapshots or
backups. The full control 1910386 depends on 1910379, the
verified QUMOND output from 1910324, and the original Lambda
CDM output from 1804895. The control writes one snapshot at
\(a=0.025\). Job 1910387 runs the matching G451 analysis.
Job 1910401 compares the two analyses after the original pair
1910332, the matched pair 1910387, and smoke test 1910400 pass.
The original pair continues to govern the existing G451
production dependencies.

The [comparator self-check](comparator_self_check.json) takes
both inputs from the same verified redshift 48.982 pair. All
nine measured quantities give a zero Lambda CDM solver
difference. Both cosmology contrasts agree exactly in the
self-check. Separate outputs from the matched control provide
the inputs for the redshift 39 measurement.
