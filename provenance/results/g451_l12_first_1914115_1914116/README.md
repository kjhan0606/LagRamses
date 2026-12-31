# Verified first hydro step for the G451 level-12 control

The two runs used the [level-12 truncation and gas inputs from job
1914078](../g451_l13_prepare_1914078/). Both loaded the fields at redshift 99 and passed the first-step checks. ΛCDM took 8 min 30 s and
QUMOND took 7 min 43 s. The jobs wrote no snapshots or backups.

The ΛCDM and QUMOND runs began with 51,188,656 and 48,583,578 leaf
cells, respectively. These are inventories for the entire zoom box.
The largest relative residual reported by the QUMOND solver was
$9.65\times10^{-10}$. The [reader report for ΛCDM](l/reader.json)
and [reader report for QUMOND](q/reader.json) include the initial
mesh, masses, and solver diagnostics.

The successful reader jobs released the L12 continuations 1914121
and 1914122. Each continuation targets one checkpoint at
$z=84.470978$. A matched comparison with the L13 runs still
requires the evolved outputs from both resolutions.
