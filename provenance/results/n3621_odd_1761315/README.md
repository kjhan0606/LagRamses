# NGC 3621 stellar asymmetry at fixed radial light

Grammar 1761315 at c6daf991 used the [4 arcsec gas fields](../n3621_relative_1761289/README.md) unchanged. The [experiment](../../tools/n3621_odd.py) takes the same nonnegative ring luminosities, four centres, two angular softenings, two profile estimators, three background choices and two mass-to-light ratios. Within each 8 arcsec ring, split the W1 pixels into 16 or 32 equal angular sectors in the deprojected plane. Subtract the common median sky from each sector median, clip negative weights to zero and normalize to preserve the original ring total exactly. Use uniform light if any sector has fewer than five pixels or all weights vanish. Angular weights are fixed within each centre and sector scheme as the radial normalization varies. No foreground catalogue, molecular gas, or measured velocities enter.

The axis control uses uniform weights. The even model averages diametrically opposite weights. The full model retains both parities of the sector reconstruction. A further control imposes uniform light inside 64 arcsec while keeping all measured angular weights farther out. Integrate the softened force on 1024 azimuths per ring. Check the uniform field against the original quadrature and verify zero central field and equal opposing projections for both symmetric controls. Each archived stellar array begins with the two components of negative central acceleration followed by the inward projections ordered as the gas fields. All fields are in m/s² per unit mass-to-light ratio.

Each [summary](summary.csv) row counts 480 combinations. An outward or zero inward projection fails the comparison, recorded as infinite mismatch. These counts are sensitivity cases with shared data. They cannot be interpreted as probabilities.

## Results

Neither sector count yields a single centre-subtracted pass in any of the four models. The minimum mismatch for the even field rises to 0.09792 and 0.09907 dex at 16 and 32 sectors. With all angular structure retained, 419 and 372 of 480 cases respectively contain at least one non-inward projection after centre subtraction. Imposing a symmetric core reduces these counts to 183 and 216. The full models also yield zero raw passes.

The large response is specific to the assumed stellar field and central reference. Sector medians from a highly inclined disc can contain unrelated sources. An acceleration at one point need not track a galaxy's bulk motion. These projected signs are not measured gas motions or evidence against a gravity law. Keep the target exploratory.
