# Which galaxies change the spectral test of rotation curve structure?

The [previous test](wallaby_unrestricted_emission_2026-12-21.md)
found excess detections under smooth NFW injections at fixed projected
H I intensity. We used the same simulated data to trace the source
and try a correction. We did not open observed spectra or velocity
maps. All tests use prescribed NFW haloes. They do not yet compare
QUMOND with the halo response in a matched hydrodynamic zoom.

## Changing one galaxy at a time

[Grammar 1796747](results/rar_p2_hiswap_1796747/swaps.csv) tested
all 64 ways to assign the original or altered profiles to six galaxies.
Every survey contains all six galaxies. Only the origin of the emission
inside a beam changes. We use the two-profile fit with the conservative
threshold and hold the noise, rotation signs and model draws fixed.

For each galaxy we averaged its incremental effect over all orders of
substitution. We calculated these Shapley values for each simulated
survey and verified that their sum equals the change in its decision.
The [table](results/rar_p2_hiswap_1796747/fields.csv) also records
the shift in the log likelihood ratio with gravity fixed to its input
value and with equal prior weights for the two gravity laws.

Counts below are false detections of structure in 512 smooth NFW
surveys after eight updates. J124350 and J124531 are the third and
fifth fields. Bit zero in the mask corresponds to J104016.

| Fields with changed line profiles | Mask | Constant SFR | Formed mass |
|---|---:|---:|---:|
| None | 0 | 9 | 13 |
| J124350 and J124531 | 20 | 31 | 48 |
| Other four | 43 | 16 | 17 |
| All six | 63 | 54 | 60 |

J124350 and J124531 contribute 3.12 and 3.02 percentage points
under constant SFR, and 3.34 and 4.13 under formed mass. The pilot
J124433 contributes −0.78 and −0.81 points. Changes can interact
at the decision threshold. These two galaxies were identified after
inspection and remain in the sample.

## Projecting out changes in the line profile

[Grammar 1796756](results/rar_p2_hinull_1796756/geometry.csv) whitened
each field using the adopted channel and beam covariance. For a given
galaxy we formed the change in the projected spectrum between zero
and one unrestricted brightness update. We used the 1024 training
draws under each stellar prescription and pooled both gravity labels
and the full and smooth curves. Both rotation signs have equal weight,
so the expected mean change is zero. The leading eigenvectors of the
uncentred second moment span the directions most affected by the
weak perturbation. We checked for overlapping draw indices across
the training and evaluation sets, including across stellar prescriptions.

We projected the data and both template libraries onto the orthogonal
complement of either the first direction or the fewest directions
accounting for at least 95 per cent of the squared change. We verified
unit noise covariance on this complement. The 95 per cent refers to
the training perturbation only. It is not a confidence level. The basis
uses no signal from eight updates. The tests are exploratory because
the failure of the original method on these surveys was known before
we designed this correction.

Each fit uses the more conservative of the calibration thresholds for
the two gravity labels and the three annular brightness treatments
(random mixture and the two individual endpoints). We checked the
baseline against 1796717, including all sample definitions used here.
The [rates](results/rar_p2_hinull_1796756/rates.csv) test whether the
physical log speed ratio is distinguishable from its smooth quadratic
component. The two speeds have the same geometric mean under either
construction. Features common to both speeds can survive in the
smooth control.

## Which correction helps?

![Change by galaxy, false positives and power](results/rar_p2_hidecomp_1796776/sensitivity.png)

[PDF](results/rar_p2_hidecomp_1796776/sensitivity.pdf). Left, the
contribution of each galaxy to the change in the NFW false-positive
rate for the original fit. The other panels show results after eight
updates. Q denotes QUMOND. All uses every direction. The −1 and −95%
rows remove the leading direction and the set explaining 95 per cent
of the weak perturbation, respectively. The dotted line marks 5 per cent.

[Grammar 1796776](results/rar_p2_hidecomp_1796776/intervals.csv)
resampled the calibration and test surveys separately 2000 times.
The same indices apply across models and interventions. We recomputed
the threshold for every resample. Bars span the 2.5th and 97.5th
percentiles. They describe Monte Carlo uncertainty conditional on the
template library, fitted basis and these galaxies. They do not capture
uncertainty in extrapolating to other galaxies or emissivities.

Rates below are percentages for constant SFR and then formed mass.
Mean detection gives equal weight to both gravity labels.

| Removed per galaxy | False Q | False NFW | Detection Q | Detection NFW | Mean detection |
|---|---:|---:|---:|---:|---:|
| None | 0.78 / 0.78 | 10.55 / 11.72 | 16.21 / 11.91 | 69.34 / 66.60 | 42.77 / 39.26 |
| First direction | 1.95 / 1.17 | 5.86 / 8.98 | 26.76 / 17.77 | 53.71 / 54.69 | 40.23 / 36.23 |
| 95 per cent (2–5 directions) | 2.34 / 1.76 | 5.66 / 4.49 | 14.65 / 7.23 | 29.49 / 27.54 | 22.07 / 17.38 |

Removing the first direction reduces false detections for NFW by
4.69 and 2.73 percentage points. The paired percentile intervals
for the reductions span 1.17–8.98 and 0.59–7.23 points. The absolute
rates still do not establish control at 5 per cent for each gravity
law. The more aggressive projection loses 20.70 and 21.88 percentage
points in mean detection. For example, in J124531 under constant SFR
only 24.7 per cent of the squared NFW structure signal survives this
projection. Even without the strong perturbation the mean detection
rates fall to 26.07 and 17.77 per cent.

Use the first direction as a sensitivity check. Do not discard either
galaxy or select a correction on the basis of this test. Higher
resolution H I maps of J124350 and J124531 would directly constrain
the structure most relevant to this result. The NFW excess is a
property of a mock detection procedure and cannot identify a preferred
gravity law in the observed galaxies.

Compact results and scripts are archived here. The per-draw scores
and basis matrices are in the Grammar analysis directory
`/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_hinull_1796756`.
