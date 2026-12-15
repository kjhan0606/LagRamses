# Mass transfer during fresh sink formation

The [source run](../g434_fresh_1755055/README.md) failed its stellar
dispersion check. Its two logs are retained and pinned. This separate
audit concerns the finite material and energy records only.

The build log for 1755026 identifies patch/cuRamses/courant_fine.kjhan.f90
and patch/cuRamses/update_time.f90. The former sums leaf gas density
times volume. The latter records the first nonzero mass_tot as its
reference. Thus mcons measures a fractional change in gas. The comparison
below uses the gas at pre-AGN boundaries 1 through 4 divided by its
value at boundary 1. Those inventories and the Courant sum are evaluated
at different points in the step. Only agreement at printed precision is
tested. The physical black hole first appears in pre-AGN inventory 3,
since the seed forms after the AGN call at boundary 2.

The mass budget starts at boundary 0. It counts gas, stars, one physical
black hole and the mass equivalent of integrated radiation. Cloud
particles represent the same black hole. CDM is checked separately.
The audit also checks gross and retained mass, all 18 donor fields,
transferred momentum and gas thermal increments against their receipts.
The final boundary excludes subsequent accretion, whose individual
transactions are still checked. All reported masses use code units.

Grammar 1755141 used [audit 759590d](../../tools/g434_fresh_mass.py).
Both runs returned identical [budgets](summary.json). The change in gas
from boundary 1 to 4 was −1.63954%, reproducing the printed −0.0164.
The final 215 star particles held 0.00399432049. Black hole mass was
6.79603e−10 and radiated mass was 6.40750e−12. Across five boundaries
the largest absolute drift was 8.33e−16, or 5.33e−15 relative to the
initial gas mass. CDM was unchanged at logged precision. Of 6327 donor
receipts per run, 2109 followed the last inventory. The two positive
thermal increments were 1.336e56 and 1.168e56 erg. These are local
deposition checks. They do not establish global energy conservation.

The three invalid single-star dispersions remain a failure of the original
run. The same analysis was queued as 1755145 after the corrected solver
replay 1755132. The original result does not certify that replay.
Check results.sha256 here and parents.sha256 on the shared filesystem.
