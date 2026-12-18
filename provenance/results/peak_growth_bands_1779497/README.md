# Growth from long waves under both signs of the input

For the 100 Mpc/h baryon-only parent, use the [band definition](../peak_growth_bands_1779486/)
and the [Newtonian control](../peak_growth_bands_1779487/). F denotes
the density change since z = 99 when all initial modes are present.
L uses only initial wavelengths longer than 25 Mpc/h. Both fields
are measured at a = 0.020007157295234. We evaluate 1 − ‖F−L‖²/‖F‖²
in the same modes for each sign. For the odd and even rows we first
take half the difference or half the sum of the two signs in each
field separately. The table uses modes 4 through 112 across the box.

| Component | QUMOND raw | QUMOND smoothed | Newtonian raw |
|---|---:|---:|---:|
| Original | 0.91623 | 0.92355 | 0.00085 |
| Reversed | 0.91454 | 0.92337 | 0.00087 |
| Odd | 0.99481 | 0.99910 | −0.51697 |
| Even | 0.03356 | 0.02388 | 0.00102 |

The response that changes sign is predictable from the long input
in this QUMOND realization. The component common to both signs is
poorly predicted. The Newtonian odd signal is small and the negative
score compares against this small denominator. These scores are not
independent fractions of variance. The same long waves enter both
signs. At modes 96–112 the QUMOND scores are negative for either sign.

The [separate difference calculation](../peak_flip_response_1778520/)
gives QUMOND odd scores 0.99997, 0.99960, 0.99466 and 0.91513 for
the four successive octave bands from mode 4 to 64, agreeing with
bands.csv. [1778518](../peak_long_sites_1778518/) and
[1778519](../peak_long_sites_1778519/) give original and reversed scores
of 0.92153 and 0.92668 at 8192 random sites after one-cell smoothing.
The scores at 54 original QUMOND peaks fall to 0.55833 and 0.44820.
Site selection matters.

[1779590](../peak_growth_time_1779590/) halves the time step only in
the original full reference. The raw total score increases by 5.56e−8.
The largest raw band change is 6.82e−5. The [long-only replay](../peak_long_retry_1778502/)
uses first-order transport on its last two steps. The reference check
cannot bound this change or establish time convergence of the replay.
These results concern one periodic realization with a specified GR seed.
They do not establish halo formation, a galaxy RAR or a comparison with
a full LCDM universe.
