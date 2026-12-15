# Which prediction limits recovery?

Grammar 1752603 finished on grammar047 in 5 s. The [check and figure
script](../../tools/plot_mhongoose_recovery.py) reads the [8,568
cases](../mhongoose_recovery_1752550/README.md), rejects duplicate keys,
and recomputes each Gaussian probability using the complementary error
function. The recomputed probabilities match the stored values to
within 1e-12. All summary counts, margins, and probability minima agree.

For each input, the table gives the minimum probability of placement
on the correct side of the broad threshold. All rows use the same
fixed broad weights within a galaxy, zero displacement, 1 km/s
centroid rms, and no streaming. The threshold distinguishes QUMOND
from the group of alternatives. A correct control decision does
not identify the particular control.

| Input | NGC 7424 | ESO 300-G014 |
| --- | ---: | ---: |
| QUMOND | 0.826 | 0.690 |
| NFW | 0.991 | 0.980 |
| DC14 | 0.996 | 0.973 |
| Empirical RAR | 0.664 | 0.563 |
| Smooth velocity curve | >0.999 | >0.999 |

The empirical RAR supplies the limiting control in both galaxies.
For the broad score the largest Gaussian centroid rms compatible
with at least 90 per cent correct classification in every centred
case is 0.330 and 0.123 km/s, respectively. For the separate halo
score the corresponding values are 1.426 and 0.927 km/s. The
90 per cent level is a descriptive sensitivity scale chosen after
the recovery experiment. The calculation divides the minimum
signed distance in unit rms errors by the standard normal 90th
percentile. In the [breakdown](products/breakdown.csv) sigma90
equals zero if any valid noiseless classification fails. Incomplete
rows describe only available cases. The [figure](products/mhongoose_recovery.pdf)
gives the minimum over both classes for each score. The conditional
predictions require independent validation.
