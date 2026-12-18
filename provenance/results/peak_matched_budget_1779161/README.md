# Why do the early LCDM and QUMOND forces differ?

Grammar 1779161 joined [the gas reconstruction](../peak_gas_window_1778844/),
[the CDM reconstruction](../peak_lcdm_components_1778969/) and the
[matched fields](../peak_fixed_pc_1778776/). The same 343 positions
and inner and outer windows enter every term at a = 0.01007596192292711.

Write Q and L for the recorded QUMOND and LCDM vectors. Let U and B
be the reconstructed Newtonian forces from the respective gas fields,
C the direct force from CDM particles and A the force from the native
CIC masses. All vectors are differences of two spherical averages.
At L14 the norm ratios obey Q/L = (Q/U)(U/B)(B/L).

| Proper pc | Q/U | U/B | B/L | Q/L |
|---:|---:|---:|---:|---:|
| 365 | 6.862 | 4.213e−5 | 0.1139 | 3.292e−5 |
| 729 | 6.846 | 4.958e−5 | 0.1124 | 3.815e−5 |
| 1000 | 6.842 | 5.584e−5 | 0.1112 | 4.247e−5 |

The vector identity Q−L = (Q−U) + (U−B) − C + (C−A) + (B+A−L)
closes within 1e−14 in relative norm. At 729 pc, the projection of
−C on Q−L divided by the squared norm of the gap is 0.961. The
corresponding gas difference projects to 0.051. Individual terms
can cancel. These projections are not variance fractions. Q−U
includes reconstruction error. B+A−L includes differences between
the sampled AMR force and a continuous kernel.

The weak compensated gas signal in the QUMOND run matters even
though Q exceeds U. Gas fields, backgrounds and transfer functions
differ across models. This is an early peak, not a galaxy RAR.
Jobs 1779156 and 1779162 request component reconstruction and the
same comparison after the later matched snapshots become available.
