# Distributed QUMOND gas evolution through AMR changes

Grammar job 1762766 ran the same lagRamses executable on one and four
ranks. It evolved a cosmological gas cube for two coarse steps from
redshift 49 with heating and cooling and a fixed three-level grid. It
also evolved a periodic moving gas wave through 24 coarse steps and
eight refinement changes. Both decompositions chose the same cells
to refine and coarsen. The wave test ends with 2080 leaves.

The independent [replay](summary.json) used the saved force and kick
records. It checks the spatial cell keys, Poisson residuals, periodic
gauge, both gravity half-kicks, kinetic work, positivity of internal
energy, common time step, and global mass, momentum and energy around
each regrid. In the adaptive calculation the largest gas inventory
change during a regrid is 3.34 × 10⁻¹⁵ of the corresponding integrated
absolute field. The largest difference in a force component across
the decompositions is 4.86 × 10⁻¹⁴ of the corresponding peak. Relative
Poisson residuals are below 10⁻⁹.

The runtime exchanges child fields before the parent restriction.
Each coarse step uses one shared clock and publishes the new force
for the last half-kick. A change in the native AMR topology forces
all ranks to discard stale leaf indices and rebuild the exchange.
The FFT preconditioner currently replicates the base-grid inverse.
The distributed path admits gas only. It leaves stellar particles,
sinks, adaptive load balancing and restarts for separate validation.

The evolution job wrote all four expected completions. Its initial
audit compared the half timestep at bit precision after two different
text formats rounded the same value. Grammar job 1762774 rechecked
the archived outputs with a tolerance of 2 × 10⁻¹⁵ for that comparison.
No hydro run was repeated for the audit.

The compressed logs, namelists, execution and replay scripts in this
directory preserve the effective setup. The original manifests refer
to their respective GPFS directories. Both stages produced zero
simulation snapshots and backups.
