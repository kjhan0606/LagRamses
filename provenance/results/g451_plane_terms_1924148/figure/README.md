# Direction of the radial peculiar acceleration

[PDF](g451_signs.pdf) and [PNG](g451_signs.png) plot the verified
[fractions](../measured/fractions.csv) from Grammar job 1924148.
The [renderer](../plot.py) reads the 576-normal rows and prints
percentages on a common scale from 0 to 100. No new field solve
enters the plot.

Each panel gives the percentage of solid angle over which two median
radial peculiar accelerations have opposite signs at a common centre,
plane and proper radius. We subtract the acceleration of the centre.
The medians use 128 azimuths on the 512³ periodic mesh. Columns give
proper radii in kpc. The two peaks are density maxima in gas with a
tracer fraction above one half, including the buffer.

The first row compares ΛCDM gas and CDM under Newtonian gravity
with QUMOND gas under QUMOND. The second removes CDM at fixed ΛCDM
gas under Newtonian gravity. The next two change the law for each gas
distribution alone. The last two change the gas distribution at fixed
law without CDM. A value of zero indicates no sign reversal among the
sampled orientations. The acceleration magnitudes can still differ.
The homogeneous background term is excluded. The values describe a
single region before stars form and are unrelated to galaxy counts.

Run `python3 -IsB ../plot.py ../measured` from the figure directory to
render the figure in the measured directory. The [table notes](../measured/)
give the two resolutions, azimuth tests and qualifications.
