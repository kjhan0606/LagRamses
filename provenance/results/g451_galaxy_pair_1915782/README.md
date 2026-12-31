# Galaxy maps and rotation curves for the first usable G451 pair

The comparison job makes a face-on stellar mass map and a cool-hydrogen
mass map for each G451 galaxy. The map uses the stellar centre and spin
from the accepted rotation analysis. It bins positive-mass stars and
cool hydrogen at native AMR leaf centres in a 16 proper kpc square.
The spherical aperture extends to 16 proper kpc. Both simulations use
the same pixel size and surface-density scale for each tracer. A 4
proper kpc bar marks scale inside each panel.

The rotation panels show the circular speed inferred from the radial
force, the intrinsic gas streaming speed and the median line-of-sight
fit at 60 degrees. The sightline range spans resolved views that
recover the intrinsic rotation sense. The panels use common accepted
radii and show gaps where a radius fails the comparison. Hydrogen mass
in gas with $T/\mu \le 2\times 10^4$ K weights the fit and the map. The maps and fits describe a mass-weighted
projection with a zero-width beam.

The job saves `surface_mass.npz`, `galaxy_pair.pdf` and the existing
kinematic and RAR tables from the same two checkpoints. It records the
fraction of mapped cool hydrogen mass from leaves wider than a pixel.
The maps require the verified comparison decision, which checks for
stellar centres, a consistent sense of gas rotation at adjacent resolved
radii in each stellar frame, and the enclosed ΛCDM particle-count criterion.

Twenty-seven tests passed. A separate native-format fixture recovered
the expected stellar and cool-hydrogen masses from the HDF5 inputs
and verified the adjoining map panels. Grammar planner 1915782 uses
the tested revision and waits for G451 output jobs 1915476 and 1915477.
It supersedes pending planner 1915655. The [Slurm record](slurm.psv)
gives the state on registration. The first common outputs were awaiting
allocation.
