# Does averaging through the gas layer change the inferred response?

In the [20 Myr switch experiment](../iv_eq20_1894903/README.md), the
outer three rings have smaller RAR residuals after the switch than in
the weak control. The mean shift is −0.242 dex when the acceleration
comes from the midplane force and −0.00313 dex when it comes from gas
rotation. Both shifts are negative. Subtracting the inner shift nearly
cancels the latter because the rotation residual declines at small
radii too.

[Response by radius](response.pdf) · [Ring differences](profiles.csv) ·
[Inner and outer contrasts](summary.json)

D is the outer mean log residual minus the inner mean. Each mean uses
three rings and excludes the central ring of the seven. The figure
shows differences between the runs at each radius. The table gives
the resulting change in D, in dex.

| Force sampling | D change from gravity | D change from rotation |
| --- | ---: | ---: |
| Median around each circle at the midplane | −0.148755 | +0.000626 |
| Midplane weighted by gas column mass | −0.148798 | +0.000671 |
| Through the disc weighted by cell gas mass | −0.145402 | −0.000045 |

The last two rows use the same horizontal weights. The azimuthal
velocity in each ring is identical across all three estimators for
a given branch. Only the reference acceleration changes in the rotation
column. The reversal of sign near zero therefore does not indicate
reversed gas motion. The gravitational contrast changes by about
0.0034 dex between the two matched weighting schemes. Both estimates
give a much larger response from gravity than from gas rotation.

Grammar job 1895087 reproduced the independent component differences
and the original midplane contrasts from job 1894903. The profiles
compare a sudden increase to a constant weak field. These runs have
different final fields and cannot test a history effect at fixed
present field. [The matched experiment](../iv_ramp_1895061/README.md)
uses the same analysis in job 1895094 after all three evolutions pass.
The slow and fast histories have integrated fields of 0.465 and
0.357 a₀ Myr, respectively, by construction. A detected difference
would include this unequal exposure.

In the CSV, gravity and rotation without a suffix are differences of
accelerations in m/s². Their suffixed counterparts are differences
of log RAR residuals in dex. The bar and total columns give differences
of accelerations in m/s² for each choice of sampling. The figure uses
the first and last rows of the table.
