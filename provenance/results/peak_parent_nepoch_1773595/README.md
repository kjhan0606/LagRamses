# Newtonian gas control with half the time step

Grammar 1773595 advanced all 16,777,216 cells on the periodic 100 Mpc/h
mesh for 621 steps of 0.0425. It reached a = 0.020007157295234. The maximum
relative gravity residual was 6.10e-13. The gas mass in code units was
1.0000000242608. No stars or sinks formed. The calculation used the same
baryon-only initial fields as the QUMOND run. It isolates the gravity
prescription and has no CDM particles.

[Grammar 1773624](../peak_parent_energy_1773624/summary.json) independently
checked the single HDF5 output. Every leaf had positive raw internal
energy. The minimum specific thermal energy was 0.475153 km²/s². The
mass-weighted rms gas and sound speeds were 2.85426 and 0.72709 km/s.
The inventory matched the logged gas mass, momentum, energy and rms
force. The printed econs is a normalized change in total gas energy and
does not include integrated gravity work.

The earlier step size of 0.085 crossed the requested scale factor at
a = 0.020033853465932. These output times differ. Use matched steps
for convergence comparisons. This archive includes the compact outputs
and original manifests. The full manifests passed on Grammar. The HDF5
data and rank logs remain in the original run directory.
