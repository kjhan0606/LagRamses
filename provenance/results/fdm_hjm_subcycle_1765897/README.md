# Native two-step HJM–wave subcycle with verified signed mass closure

Grammar 1765897 used the isolated executable from build 1765870,
revision `bc9f2aa1`, and repeated the fixed 4096-oct L6–L7 fixture
with CN solver tolerance 1e-13. It completed four parent and eight
child steps with zero gas–FDM interval mismatches. It wrote no
snapshots or backups. The remote input and artifact manifests and
the [clock and flux report](clock.json) passed verification.

The parent advanced once over the sum of the two child intervals
per step. The requested parent credit agreed with the accumulated
fine credit within floating-point rounding and was applied once.
The maximum signed total mass imbalance divided by unsigned face
transport was 1.07e-9. The largest independently reconstructed CN
relative residual across 16 fine half-drifts was 6.91e-15.
The [earlier tolerance trial](../fdm_hjm_subcycle_1765872/) had the
same clock agreement and a maximum relative mass imbalance of
5.37e-5. The tighter solve met the unchanged 1e-6 acceptance
criterion on each parent step.

The two fine intervals were equal within each parent step in this
fixture. Native unequal child durations, multiple active interfaces,
MPI domain crossings, and convergence of the force and transport
remain unverified. The synthetic audit exercises unequal durations.
