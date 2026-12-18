# Reciprocal peak selection in the seed-zero 100 Mpc/h box

Grammar 1773452 fixed positions from the two initial fields at z = 99.
The coordinates are zero-based periodic xyz cells. Q uses the GR
baryon-only gas input to QUMOND. L uses total matter in LCDM after
depositing displaced particles by cloud in cell and adding the gas.
We selected 3³ local maxima above or equal to twice each field's own
rms after applying the same Fourier band (4 through 112) and Gaussian
smoothing of width one cell. The original 54 Q sites agree exactly.
Random sites are a uniform sample without replacement, independent of
selection, so overlaps are allowed.

| Selection | Sites | Q ≥ 2 rms | L ≥ 2 rms | Median distance to Q peak (cells) | Median distance to L peak (cells) |
|---|---:|---:|---:|---:|---:|
| Q peaks | 54 | 54 | 1 | 0 | 8.15 |
| L peaks | 13610 | 213 | 13610 | 34.54 | 0 |
| Random | 8192 | 196 | 215 | 33.83 | 6.40 |

No cell is a selected maximum in both fields. This by itself is weak
evidence since only 54 of 256³ cells are Q peaks. The spectra, deposition
and relative peak abundances differ. Neighbouring cells are correlated.
One seed cannot establish a population difference. These are fixed
Eulerian sites, not identified halo pairs or candidates for zoom
production. Job 1773454 requires all three verified snapshots and will
compare gas changes at the same scale factor. Only the Q and Newtonian
baryon runs isolate the gravity prescription.
