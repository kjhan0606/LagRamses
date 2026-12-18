# QUMOND cooling replay on the L14 zoom

Grammar 1776378 completed one hydro step in 1 h 02 min 36 s with 16 MPI
ranks. It used the same input files and executable as the QUMOND pilot
1775939. Only cooling_varmax changed from 4 to 256 in the namelist.
The mesh had 47,607,589 leaves. The calculation ended at a =
0.01000222816632185 with no stars, sinks, regrids, snapshots or backups.

Grammar 1776411 compared gas energy before and after each cooling call.
The sum increased by 1.32068e-16 in code units at both settings. Grammar
1776441 used decimal arithmetic on the logged inventories. Each of the
seven levels gave identical printed increments across settings. At L14
the heat input was 9.05101e-22 in code units. The decimal display bound
on the difference between settings is 2e-27 per level. This bound covers
formatting only. The test cannot establish cellwise or late-time convergence.

The Newtonian gas control uses the same baryon-only initial conditions.
The LCDM pilot has a different background and elapsed proper time. For the
baseline comparison see ../peak_heat_volume_1776430. The Newtonian control
isolates the force prescription within the baryon-only background.
