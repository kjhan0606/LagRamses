# Group 451 in QUMOND at redshift 48.9821

Grammar job 1804835 wrote the fourth QUMOND checkpoint at step 621
and completed in 17 h 29 min 45 s. Job 1880119 verified the checkpoint
and measured the gas in 39 seconds on one CPU. The analysis read
only the [new output](snapshots.txt) and earlier compact tables.
The [report](report.json) covers QUMOND alone. No ΛCDM centre,
velocity or mass at the same epoch enters any of the measurements.

## Gas mass and stellar births

At fixed comoving coordinates the gas mass fell in all 2,015
[parent cells](sample.csv.gz) between redshifts 58.832 and 48.982.
The total fell by 0.241% over the interval and by 0.424% since
redshift 99. The mean gas density in the region is 0.99557 times
the cosmic mean baryon density. Gas can cross the cell boundaries. The largest
fractional change in the box gas mass across the 141 updates was
1.01e-13 or less relative to the first checkpoint.

No stars or sinks have formed. Using the hydrogen fraction in the
star formation routine, the peak density in the tagged gas was
0.02398 per cubic centimetre. The threshold was 4.807 per cubic
centimetre. No tagged cell passed the density cut or reached level
20. The finest tagged cells at level 12 spanned 181 proper pc.

## Gas motion

The [velocity measurements](measurements.json) give a bulk speed
of 15.42 km/s in the initial region. The mass-weighted rms speed
about the mean rose from 0.478 to 0.875 km/s. The rms sound speed
fell from 0.868 to 0.726 km/s. The ratio rose above unity. The
three-dimensional rms speed includes ordered velocity gradients,
so the ratio alone cannot establish shocks or rotation.

We measured six rings around each of three hydrogen density maxima.
We located the peaks in the tagged gas, in the initial volume, and
in the 175 cells common to all five parent selections. On all
18 rings the magnitude of the mean azimuthal speed fell below
both the rms radial speed and the azimuthal velocity dispersion.
Around the peak in the 2,015 cells, the density-weighted mean radial
velocity on spheres was outward at each sampled radius.

| Proper radius in kpc | Mean azimuthal velocity on ring in km/s | Mean peculiar radial velocity on sphere in km/s | Mean proper radial velocity on sphere in km/s |
| ---: | ---: | ---: | ---: |
| 0.25 | −0.000131 | 0.00584 | 1.33 |
| 0.50 | +0.000227 | 0.0127 | 2.66 |
| 1 | +0.000023 | 0.0249 | 5.31 |
| 2 | −0.000041 | 0.0497 | 10.62 |
| 4 | −0.000350 | 0.0999 | 21.24 |
| 8 | +0.000564 | 0.2000 | 42.48 |

The table uses 64 angles per ring and 1,152 directions per sphere.
The inner ring samples only ten distinct cells. At 8 kpc the
widest cell on the ring spans 1.45 kpc. The small values and changes
of sign do not resolve a rotation curve. No disc radius can be
assigned at the sampled radii.

## Time to the next scheduled output

The last four and twelve updates through step 621 cost 441.24 and
442.65 seconds per update on average. The [same clock calculation](../../tools/g451_pair_eta.py)
projects about 158 more updates to redshift 39 or 19.36 to 19.42
hours without queue delays. We omitted the extra update after
the checkpoint. The forecast assumes a similar mesh and cost
per unit of simulation time. It does not estimate when stars
or a disc will form.
