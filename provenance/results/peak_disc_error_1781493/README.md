# NGC 2403 at 1.77, 2.18 and 2.57 kpc

[Grammar 1781435](../peak_disc_spacing_1781435/) recomputed the Newtonian
and QUMOND fields on 512³, 1024³ and 2048³ uniform meshes in the same 64 kpc
periodic box. It used the FR02 gas reconstruction and a fixed stellar
profile. The 125 pc solutions reproduced the compiled speeds at all 64
radii within 1e-5 km/s. The halo contribution at each stellar mass-to-light
ratio was held fixed across meshes. Grammar 1781493 verified the halo
against the archived 256 kpc calculation at both shared cell widths.

The contrast is the central log acceleration minus the interpolation
between its neighbours in log radius. The triplet comes from the prior
SPARC baryon screen. It differs from the radii in the earlier Table 2
analysis. These are exploratory measurements of one feature.

| Disc M/L | QUMOND minus NFW at 125 pc | 62.5 pc | 31.25 pc | Last change |
|---|---:|---:|---:|---:|
| 0.5 | 0.002883 | 0.003199 | 0.003319 | 0.000120 |
| 0.7 | 0.001100 | 0.001325 | 0.001415 | 0.000090 |

All entries are in dex. Enlarging the box from 64 to 256 kpc at 62.5 pc
changes the gap by −0.000027 and −0.000019 dex, respectively. No 256 kpc
comparison is available here at 31.25 pc. The last mesh change measures
sensitivity and gives no absolute error bound.

The observed contrast is 0.01962 dex. Propagating the velocity errors to
first order gives 0.02003 dex for independent rings. A correlation matrix
with equal weights on the identity and an exponential kernel gives 0.01752
and 0.01554 dex at lengths 0.5 and 2 kpc. These are assumed covariances.
At 31.25 pc the model separation is 0.166–0.214 times the uncertainty for
M/L 0.5 and 0.071–0.091 for M/L 0.7. This feature alone has little power
to distinguish the two predictions. The comparison tests a prescribed
disc and one halo prescription. It does not certify AMR force convergence
or constrain galaxy formation in either cosmology.
