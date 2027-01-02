# Early gas concentrations in the G451 volume

[Grammar job 1919072](account.psv) tested whether the delay between the
gravity and gas updates affected our selection of ΛCDM density peaks.
The eight ranks finished in 16 min 55 s. We held the gas density fixed
and updated the potential, acceleration and momentum before advancing
the gas. The [original catalogue](../../g451_well_history_1918986/)
already sampled the QUMOND fields at the gas epoch.

| Redshift | ΛCDM peaks with full coverage | Passed with saved gravity | Passed after update | Searchable QUMOND cells | QUMOND cells above the mean |
| --- | ---: | ---: | ---: | ---: | ---: |
| 58.83 | 2,638 | 68 | 68 | 8,253,372 | 0 |
| 48.98 | 2,180 | 100 | 97 | 8,253,055 | 0 |

The [selection](../../../tools/g451_gas_wells.py) requires a strict
local maximum above the cosmic mean gas density after smoothing over
three cells along each axis. At both radii the minimum of each potential
must lie within two cells of the density peak. At least half the core
gas mass must belong to the central connected region in which the
escape barrier exceeds the sum of specific kinetic energy and enthalpy.
We check this condition with and without the homogeneous background.

At the earlier epoch the gravity update preserved every classification.
At the later epoch three peaks fell below the criterion and none crossed
it in the opposite direction. The [spatial matches](comparison.json)
identify 56 unambiguous pairs between the epochs. They do not establish
that individual gas elements stayed bound, formed stars or settled
into rotating discs.

In QUMOND no smoothed cell in the search region passed the density cut.
Consequently no QUMOND peak reached the energy test. The same selection
gave zero cells above the mean at redshift 39 in the original catalogue.
The [initial density comparison](../../g451_matched_density_1890450/)
places this comoving region below the mean in QUMOND already at
redshift 99. The two runs also differ in their initial spectra, matter
content and expansion histories. This comparison alone cannot isolate
the effect of the force law.

## Records

[Counts and checks](catalogue_headers.json) reproduce the corresponding
fields in the original and refreshed catalogues. The two subdirectories
contain losslessly compressed reports with all measured peaks and the
original checksums. The momentum and energy checks differed by at most
two units in the last place. No snapshots or backups were produced.
The [ledger](removed.tsv) records temporary streams and masks removed
by the job. The output and log manifests passed verification in
`/gpfs/kjhan/RAR_QUMOND/runs/g451_well_clock_OxeIkgU4`.
