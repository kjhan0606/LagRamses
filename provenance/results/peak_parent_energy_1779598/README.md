# Thermal check of the reversed long-only parent

Grammar 1779598 used 92a5f03a to read the 256³ snapshot of 1777188 at
a = 0.020007157295234. Subtracting kinetic energy from total gas energy
in every cell gives a minimum specific thermal energy of 0.16249
km²/s². The mass-weighted rms speed is 31.6403 km/s. The rms sound
speed is 0.72750 km/s. Sums of gas mass, energy and momentum and the
volume rms force reproduce the last reported inventories.

The calculation also checks the change across cooling at each of the
621 steps against the global gas inventory. It does not test individual
cell temperatures at every step or conservation of a total gravitational
energy. The printed econs diagnostic includes gravitational work.
