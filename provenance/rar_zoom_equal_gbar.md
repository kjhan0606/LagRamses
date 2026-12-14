# Comparing two bends at similar baryonic acceleration

Run `provenance/tools/rar_zoom_equal_gbar.py CUTOUT.json PAIRS.json --tolerance-dex T`
on the output of `rar_zoom_cutout_compare.py`. This reads the existing force
tables. Specify T and the physical ring grid before inspecting the rotation
curve. No matching tolerance is assumed. Use the pilot galaxies to assess
the achievable tolerance and the sampling scale before any held-out test.

At each stride (1, 2 or 4 ring intervals), form all ordered inner and outer
triplets with disjoint radial spans. Require the two central log10 Newtonian
baryon accelerations to differ by at most T dex separately in all three
reconstructions (base, wider box, finer cells). Keep matches with
nonpositive flank or total acceleration in the inventory as unsupported.
The model force gaps never enter the matching rule.

For each triplet, subtract the line through the two flanks in log radius
and log acceleration from the middle value. Positive values indicate an
upward bend. With circular speeds this is twice the corresponding
log-speed bend because the linear log-radius term cancels. Report each
bend and its outer-minus-inner difference for baryons, empirical RAR,
QUMOND, reconstructed baryons plus CDM, and the stored native force.
Subtract each CDM control's difference from the QUMOND difference.
The signed gap is stable in this test only if all six comparisons agree
in sign. The minimum absolute gap is a sensitivity diagnostic in dex.

Inspect both radial spans. Equal strides need not give equal widths in
kpc. Native support is certified only for disjoint leaves within each
triplet, no central leaf hits, and a radial separation larger than a
possible shared leaf diagonal. A failed geometric bound leaves overlap
unresolved. This check does not establish FFT resolution, independent
errors, force convergence or a detection. Rows can reuse the same rings.
The stored force can also differ in epoch from the reconstructed field.
All comparisons here condition on one source snapshot. The observable
gas motion and independent cosmological predictions require separate tests.
