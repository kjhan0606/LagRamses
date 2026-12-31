# Finite-beam rotation and RAR comparisons for G451

The projection uses the same stellar frames and cool-hydrogen mass
as the zero-width calculation. It places the hydrogen mass and
mass-weighted line-of-sight velocity moments on a common sky raster.
Circular Gaussian beams with full widths at half maximum of 0.5
and 1.0 proper kpc smooth those moments. The zero-width raster
provides a reference at the same 0.0625 proper kpc pixel size.
The fit uses the same velocity harmonics and radial samples.
The ring diagnostics report the projected minor-axis width and
the flux-weighted emitting area in beam units. Adjacent rings can
share beam area.

The comparison uses the same baryonic accelerations for all three
projections and interpolates within the same common acceleration
ranges. The rotation data show which sightlines and rings supply
usable fits at each beam width. The analysis writes compact tables
from the verified hydro checkpoints and schedules no additional
hydrodynamic snapshots. The projected tracer is cool hydrogen
mass, with the stellar orientation supplied by the simulation.

Forty-three regression tests passed. A synthetic rotating disc
stored in native HDF5 format exercised the complete path from the
snapshot to the projected rotation, shared-acceleration table,
and galaxy PDF. At two proper kpc the 1.0 kpc beam reduced the
magnitude of the fitted rotation speed from 46.13 to 43.88 km/s
in one fixture and from 60.81 to 57.85 km/s in the other.
[Regression tests](tests.log) and [fixture output](fixture.json).

Grammar planner 1915958 pins the revision that includes both the
beam analysis and verified QUMOND cooling executable selection.
It awaits first-output jobs 1915476 and 1915477 and replaces the
pending planner 1915949. Native Slurm preflights accepted both the
planner and the projected-analysis script. The simulation jobs
were awaiting priority at deployment.
[Deployment](deployment.jsonl), [Slurm checks](slurm_checks.json),
and [accounting](accounting.psv).
