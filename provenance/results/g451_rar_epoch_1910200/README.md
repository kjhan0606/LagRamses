# Pressure and radial momentum measurements for G451

Grammar job 1910200 checks the profile code at revision
ae61bfff4366f285cd6a6d878eed157f667444c0. All ten regression tests
passed. The disc fixture checks the outward support from a
declining gas pressure, the zero contribution at constant
pressure, the units of the radial budget, the AMR sampling, and
the omission of gradients at endpoint rings. The native reader
uses the verified shared output at redshift 48.982113. Neither
native snapshot contains stars. The code therefore reports no
stellar frames at this epoch. The test took 31 seconds with one CPU
and a 2 GiB request. It wrote no simulation dumps or backups.

For each interior ring around a stellar association, the profile
records the thermal pressure gradient, azimuthal velocity variance
and divergence of the radial momentum flux. The terms have units
of squared speed. The gravity term uses the same density weighting
over azimuth as the velocity moments. The median radial acceleration
used in the RAR is reported separately. The remaining difference
includes time dependence, vertical momentum transport, and errors
from sampling the flow. The radial sampling record counts the
AMR cells shared with adjacent rings and marks any overlap with
the centre cell.

Grammar job 1910207 is scheduled after the verified redshift 39
pair analysis 1910075. It replaced pending job 1910145 and uses
the pressure diagnostics as well as the existing RAR measurements.
It reads the two scheduled snapshots and writes compact ring
profiles. The hydro calculations and their output schedules were
preserved.
