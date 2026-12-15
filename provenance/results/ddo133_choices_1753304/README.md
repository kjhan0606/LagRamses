# Source geometry and speed amplitude in DDO 133

Grammar 1753304 completed on grammar007 in 8 s using
[f52a269](https://github.com/kjhan0606/LagRamses/tree/f52a2698cc1a1701859945eccbbade062b66a938).
The [exploratory design](../ddo133_choices_design/README.md)
follows the [joint comparison](../ddo133_joint_1753212/README.md)
and [velocity precision calculation](../ddo133_precision_1753249/README.md).
The comparison does not use observed rotation speeds.

## One input at a time

At the 110, 143, and 165 arcsec triplet, the QUMOND prediction for
the signed bend of log10 mean radial acceleration exceeds both halo
predictions for matching baryonic sources. The table gives the
smallest signed difference in dex over all three numerical grids.
Each intermediate row allows only the named property to differ.
Every comparison permits all nine halo parameter choices and uses
the same numerical grid for both models.

| Input allowed to differ | QUMOND minus NFW | QUMOND minus DC14 |
| --- | ---: | ---: |
| None | 0.007865 | 0.003868 |
| Outer stellar light | 0.006447 | 0.001770 |
| H I weighting | 0.006540 | 0.001519 |
| Position angle | 0.005667 | −0.004557 |
| Centre | 0.004804 | −0.005986 |
| All | −0.000746 | −0.010859 |

The sign reverses for some DC14 pairs after releasing the centre
or position angle alone. Each individual change leaves the NFW
difference positive. Releasing all four inputs admits both signs
for each halo family. The applied geometry choices test sensitivity
to the location of the sampling rings. Comparing a different origin
with the measured curve requires a new extraction at the new origin.

[Range plot](products/ddo133_bends.pdf) and [signed intervals](products/choices.csv).

## Closest log speed profiles

For the six exploratory outer rings, we minimized the distance again
after successively removing the constant and the slope in log radius.
Each entry gives 100 times (10^s − 1) for a 90 per cent ideal recovery
probability in a binary comparison with equal independent log speed
errors. The table uses azimuthal mean forces, both centres, independent
source choices, and the 62.5 pc mesh.

| Halo | Full speed | Constant removed | Constant and slope removed |
| --- | ---: | ---: | ---: |
| NFW | 3.213% | 2.443% | 0.130% |
| DC14 | 11.053% | 0.091% | 0.060% |

Removing the constant accounts for most of the loss of separation
for DC14. Removing the slope accounts for the larger loss for NFW.
The closest pair can change at every step. Direct least squares
removal of both terms reproduced the previous distances from the
correlated bend vectors. The results describe a finite family of
predictions at fixed stellar M/L 0.5. The calculations give no measure of actual
detection probability in the presence of beam smearing, correlated
errors, or gas motion in the bar.

The [speed metrics](products/speeds.csv) include separate rows for
each centre and both centres pooled. The table records the closest
model IDs in the [original model list](../ddo133_joint_1753212/products/models.csv).
