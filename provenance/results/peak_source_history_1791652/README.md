# The 69 stars formed from enriched gas

The [restart comparison](../peak_pop_restart_1791645/) used a binary
that includes the Population III prescription. Grammar 1791652
confirmed that every recorded star had a positive birth metallicity.
At step 80 the minimum was 0.001953125 and all 33 stellar progress
indicators were nonzero. At step 160 all 69 indicators were nonzero.
The final stellar mass was 0.0002095606993 in box units compared with
an initial sum of 0.0002105712942. The continuous and resumed values
agree at the precision in summary.json. The maximum birth metallicities
differ by 1.3 × 10⁻¹⁸. No stored star meets the exact zero-metallicity
condition for a Population III source.

The stellar commit ledger was off in 1791645, so the lack of log
markers alone cannot establish that result. The evidence comes from
the HDF5 particle data. Both old and integrated potential energy
diagnostics are zero in this QUMOND box. Their equality cannot establish
energy conservation. The scale factors, clock and constant agree.

In stellar_ramses_runtime.f90 the primordial source requires a fresh
calculation. The QUMOND branch also requires one MPI rank. The code
does not permit primordial feedback on the intended distributed
QUMOND zoom. Neither the identity test nor the successful restart of
the enriched case removes these restrictions.
