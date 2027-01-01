# How the search volume changes the peak in Group 451

We used the hydrogen mass fraction of 0.76 from the star formation
prescription for all six measurements. At each epoch we selected gas
with a tracer mass fraction above one half. We first searched inside
the 2,015 original parent cells and then included the buffer.
The [table](peaks.tsv) gives proper separations at a single epoch.
The separations do not trace a gas trajectory. The maximum over the
entire box also includes gas below the tracer cut.

The searches give the same position in ΛCDM. In QUMOND the maximum
rises by 0.080 to 0.155 per cent, but the position changes by 40.0 to
50.7 proper kpc. At redshift 39 only 51.09 per cent of the gas mass
in the QUMOND peak cell comes from the tagged material. The choice of
centre matters for radial projections before a galaxy forms.

Run `python3 -IsB verify.py | cmp - peaks.tsv` here. The [check](verify.py)
reads the archived tables for [redshift 58.83](../g451_pair_update_1872055/),
[48.98](../g451_pair_update_1890162/) and [39](../g451_pair_update_1923299/).
The [earliest spatial census](../g451_sf_coverage_1884299/) comes from
a separate analysis. We check both positions against the earlier
kinematic analysis, where the hydrogen abundance follows the chemical
evolution. The density values in the table use the fixed abundance.
