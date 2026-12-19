# Does gas concentrate at the intended zoom position?

Grammar 1790311 reproduced the [aperture tables](../peak_reference_aperture_evolution_1790291/)
byte for byte and compared the inner 33 parent cells to three disjoint
shells. Each sphere has radius two parent cells (0.78125 comoving Mpc/h).
The shells span radii 2–4, 4–6 and 6–8 cells, including only the outer
boundary. We subtract the shell mean gas density contrast from the inner
mean. Uniform offsets cancel. We checked the difference of nested sums
against direct shell averages at all six pilots and every 64th sample.

At z = 48.98 the current L14 centre l_PP has the largest local excess
of the two PP pilots in ΛCDM. The second centre q_PP has the larger
excess in QUMOND. Here PP marks two positive initial compression rates.
Both sites were registered before this test, at indices (210,232,191)
and (244,168,81) respectively. The values below use the nearest shell.

| Site | QUMOND excess | ΛCDM excess | QUMOND percentile | ΛCDM percentile |
|---|---:|---:|---:|---:|
| l_PP | 0.000006991 | 0.08927 | 61.85 | 99.54 |
| q_PP | 0.00004284 | 0.06972 | 94.06 | 98.05 |

Percentiles use 8192 random locations in each model separately. They
measure rank within one realization. QUMOND gives a much smaller absolute
contrast even at q_PP. At l_PP the QUMOND inner mean contrast of 0.004752
is largely shared with the surrounding gas. An increase in total gas
inside a fixed volume is therefore a weak test for a common progenitor.

Among random centres the Pearson correlation between the two models
falls from 0.144 for the inner mean to −0.00020 for the nearest-shell
difference. The farthest-shell comparison gives 0.00660. Of 8192 centres,
1348 show a positive and growing central excess in both models relative
to each of the three shells. The apertures overlap, all use one set of
phases, and the samples were selected in different ways. No independence,
significance, or null distribution is assumed.

Keep the existing l_PP calculation. Follow q_PP as a second candidate
before deciding on a further high-resolution launch. Inspect the contrast
at later epochs, the motion of the overdensity, numerical sensitivity and
the clean Lagrangian region. The parent cells do not resolve the galaxies.
These profiles cannot establish an RAR difference.

The columns min_cells and max_cells specify the two shell radii.
The growth column is the final contrast minus its initial value. The
joint_all_shells_so_far column requires positive and growing differences
in both models for every shell through the specified radius. Original
input and output manifests passed. The archived artifact manifest passes.
The first rendering in this directory has crowded y ticks. See the
updated rendering with separate scales in the time-step comparison.
