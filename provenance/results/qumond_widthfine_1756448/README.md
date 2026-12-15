# Fixed-width response on a finer gravity mesh

Grammar 1756448 used 93e366d1 with the same inputs, physical cube
sizes and solver as the [256³ analysis](../qumond_frozenwidth_1756430/README.md).
Width labels remain in L8 cell units. Each side spans twice as many
uniform cells here. The compiled density check at the original width
again has a maximum absolute error of 5.68e-13 in code units.

Reducing the cloud side from 40.44 to 2.53 proper kpc changes the
eight mean vectors by 3.806% for QUMOND and 4.009% for Newtonian
baryon gravity. The corresponding 256³ values were 3.778% and 3.979%.
At 1.26 kpc the changes are 3.839% and 4.044%. This controls uniform
grid resolution in an instantaneous force calculation. Both grids
use the same gas history evolved with broad clouds.

[Measurements](widths.csv) · [Vectors](vectors.csv)
