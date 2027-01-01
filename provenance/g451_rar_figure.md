# Projected radial acceleration in the G451 zooms

The [figure program](tools/g451_rar_figure.py) reads the compact results
of the [joint measurement](tools/g451_joint_rar.py). The program uses the
original angular and radial selections. Each page compares the level-12
and level-13 initial grids at a single inclination. A page covers one
outward-declining interval in baryonic acceleration shared by both
models at both resolutions. Different galaxies can reach the same
baryonic acceleration at different proper radii. The page index gives
the radial segments in proper kpc.

The upper panels show the acceleration inferred from projected
cool-gas rotation. The dashed line gives the empirical RAR. The middle
panels show the logarithm of the ratio of projected acceleration to
the empirical prediction. The lower panels show the QUMOND residual
minus the ΛCDM residual. Each model uses the median over accepted
azimuths on the finer baryonic force grid. The vertical lines span the
sampled azimuths and the three source grids. The lower range allows
independent choices in the two models. The code checks all three
differences against the joint measurement.

Grey bars span the 16th to 84th percentiles in the strict local SPARC
sample. Horizontal ticks mark the median. Each galaxy supplies one
branch across the whole interval. When no such branch exists or the
observation step fails, the plot omits the grey bars and the page index
records the coverage. The SPARC percentiles describe local galaxies.
The model ranges describe changes with viewing angle and force grid.
Neither range is a confidence interval. The three points per interval
sample an interpolation between adjacent annuli and are correlated.

## Execution

Run on Grammar after a successful joint measurement. Set `measurement`
to the ID of the completed measurement job. The wait job schedules
the measurement and has no galaxy tables of its own. Verify the
measurement ID and check for a pending or completed rendering of the
same measurement before submitting.

```bash
set -eu
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cd "$repo"
base=/gpfs/kjhan/RAR_QUMOND
input=$base/analysis/g451_joint_measure_${measurement:?}
grep -Fxq 'G451_JOINT_RAR_VERIFIED measure ready' "$input/COMPLETE"
test ! -e "$input/FAILED"
rev=$(git rev-parse HEAD)
script=provenance/tools/g451_rar_figure.sbatch
git diff --exit-code HEAD -- "$script" provenance/tools/g451_rar_figure.py
sbatch --test-only "$script" "$rev" "$measurement"
sbatch --parsable "$script" "$rev" "$measurement"
```

The [batch job](tools/g451_rar_figure.sbatch) requests one CPU, 2 GiB
and ten minutes. The job reads no simulation snapshots and cannot
start a hydro calculation. Under `analysis/g451_rar_figure_JOBID`,
verify `COMPLETE`, `artifacts.sha256`, `inputs.sha256`, and
`parents.sha256`. Inspect `pages.json` for the input digests, the
SPARC status and the list of panels. The program writes `rar.pdf`
only for a qualified comparison. In particular, a spin axis lost on
omission of a single star particle prevents publication of a figure
from the affected epoch. A finite tilt can still be large. Inspect
the spin measurements in `joint.json` before interpretation.

The [software checks](tools/test_g451_rar_figure.py) exercise synthetic
profiles and the missing-data cases. No fixture supplies data to a
scientific figure.
