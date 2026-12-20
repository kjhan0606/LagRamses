# Gas density peaks in the shared 100 Mpc/h volume

We checked whether selecting a dense region in one parent calculation
also selects a gas density maximum in the other. The two models use
the same random seed and different transfer functions. The QUMOND
initial perturbations use baryons alone with a GR transfer on the
adopted Lambda background. Neither gas peak counts nor their relative
positions measure the RAR.

The [search](tools/peak_z9_peaks.py) averages the gas over 33 cells
within two cell widths, keeps maxima above the mean in a periodic
nine-cell-wide cube and breaks exact ties by Cartesian index.
Each of the 256 cells per side spans 0.390625 comoving Mpc/h.
We use the [original catalogue](peak_z9_contraction_2026-12-21.md)
of 56 QUMOND peaks at z ≃ 9. Four passed the contraction tests.
This analysis follows selection of those sites and is exploratory.

## Spatial comparison

The [comparison](tools/peak_match9.py) uses the shortest periodic
distance. The primary radius is four cells, or 1.5625 comoving Mpc/h.
A pair is unique if each peak has exactly one candidate within the
radius and the associations agree in both directions. A reciprocal
nearest pair can still have competitors. We exclude tied nearest
distances from reciprocal pairs. With a larger radius unique counts
can decrease as new competitors enter. Tests include a periodic edge
and ties in both directions.

We translate the entire first catalogue by 511 distinct nonzero
integer shifts drawn uniformly without replacement. This preserves
clustering within each catalogue. The results describe chance
proximity for these fields. The translations do not supply
independent cosmological realizations.

[Grammar 1798529](results/peak_match9_1798529/summary.json) used
dd14a6a8. At z ≃ 49 there were 20 QUMOND and 9419 ΛCDM gas maxima.
The table reports unique pairs. The last two columns refer to four
cells and give the mean count after translation and the number of
translations that reached or exceeded the unshifted count.

| Catalogues | 2 cells | 4 cells | 8 cells | Shifted mean | Shifts ≥ observed |
|---|---:|---:|---:|---:|---:|
| QUMOND at 9 and QUMOND at 49 | 2 | 2 | 4 | 0.016 | 0/511 |
| QUMOND at 9 and ΛCDM at 49 | 0 | 6 | 12 | 7.638 | 414/511 |
| QUMOND and ΛCDM at 49 | 2 | 5 | 10 | 2.714 | 64/511 |

The two QUMOND associations at the primary radius are ranks 2
and 12 at z ≃ 9. Rank 2 at (15, 226, 88) coincides exactly with
QUMOND rank 6 at z ≃ 49. The nearest ΛCDM maximum at that epoch lies
at offset (2, −4, 0), outside four cells. No late QUMOND site formed
a unique triangle with both early catalogues. The spatial coincidence
in QUMOND motivates following the [tagged gas](peak_origin9_2026-12-21.md).
The tests do not establish a common gas origin or a matched galaxy.

## How much of the difference was present at the start?

[Grammar 1798546](results/peak_match_ic_1798546/summary.json) used
fb8b2741 and the original gas fields at z = 99. We applied the peak
selection at the same comoving scale as in the evolved fields. The
Pearson correlation of the two initial density contrasts over the
whole box was 0.08275. The QUMOND seed had nine peaks and the ΛCDM
seed had 10,082. The rms contrasts were 0.0008193 and 0.04325.
Multiplying the larger contrast field by the positive ratio of
these rms amplitudes preserved every position in rank order, as
expected for linear smoothing and a threshold at the mean.

Only one initial peak pair met the unique four-cell criterion.
The translations produced 1.28 pairs on average. In ΛCDM, 8450 of
the 9419 peaks at z ≃ 49 had a unique peak nearby at z = 99. There
were no such associations among the 20 QUMOND peaks. The number
of initial maxima and the volumes surrounding them differ greatly.
The small number in the baryon-only field limits this statistic.

We cannot attribute the difference in the two populations to
gravity alone. In particular, a common seed does not guarantee a
common set of peaks in the initial baryon field. The counts depend
on the smoothing radius, the local search volume and the threshold.
They describe gas, not gravitationally bound haloes.

## Hold the initial baryon field fixed when changing gravity

[Grammar 1798567](results/peak_match_gravity_1798567/summary.json)
used 1b2b0576. For each [choice of long waves](short_wave_parent_2026-12-20.md)
we compared the input gas density and three velocity files byte for
byte. The namelists differ only in use_mond. Both models evolved for
621 steps and formed no stars or sinks. The Newtonian calculation
contains baryons alone. It serves as a control for the gravity law.
The analysis reproduced all 20 positions in the full QUMOND field
and checked each mean density by direct summation.

| Wavelengths in the initial field | Initial peaks | Newtonian at z ≃ 49 | QUMOND at z ≃ 49 | Unique pairs at 4 cells |
|---|---:|---:|---:|---:|
| Full | 9 | 9 | 20 | 0 |
| Up to 25 comoving Mpc/h | 75 | 76 | 384 | 60 |

All nine original peaks had nearby Newtonian peaks in the full
calculation. None had such a QUMOND neighbour at four cells. With
long waves removed, 75 of the 75 initial peaks had a unique Newtonian
neighbour and 59 had a unique QUMOND neighbour. Between the two
evolved fields, the filtered pair gave 25, 60 and 72 unique matches
at two, four and eight cells. At four cells the translations gave
0.46 on average. There were no unique matches at those radii for the
full pair. The translated expectation at four cells was only 0.004
in that case, so zero alone gives no evidence for avoidance.

More peaks do not imply stronger collapse. Removing the long waves
decreased the largest QUMOND aperture contrast from 0.0685 to
0.0417. The filter already changes the initial population of maxima,
as well as subsequent gravitational evolution. Peak counts alone
cannot separate these effects. For paired zooms, preserve the long
waves across the periodic parent volume. Check neighbouring peaks
and the gas origin in each branch before assigning counterparts.

## Follow-up measurements

Jobs 1798547 and 1798548 use dd14a6a8. They require success of
1797725 and 1797726 respectively. The [first analysis](tools/peak_match9.sbatch)
compares QUMOND and ΛCDM at a ≃ 0.10003. The second compares the
two QUMOND step sizes. Both measure separation before testing whether
the two associated centres also meet the velocity and density criteria
in their own fields. A stable peak in one calculation can have no
counterpart. Neither job assumes that a halo or a disc formed.

Each analysis requests one CPU, 8 GiB and 15 minutes on Grammar.
The analyses read existing fields and store small tables, with no
new simulation output. The CSV columns selected_left and selected_right
refer to the contraction test at z ≃ 9 only. A zero for a catalogue
at an earlier epoch is a placeholder. Use the unconditioned counts
for comparisons that do not involve the velocity selection.
