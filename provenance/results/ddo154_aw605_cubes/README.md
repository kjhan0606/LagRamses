# DDO 154 paired AW605 channel data

Retrieved 2026-12-15 from the [NRAO LITTLE THINGS archive](https://bulk.cv.nrao.edu/littlethings/ddo154/HI/).
The unmodified [natural](https://bulk.cv.nrao.edu/littlethings/ddo154/HI/DDO154_NA_ICL001.FITS)
and [robust](https://bulk.cv.nrao.edu/littlethings/ddo154/HI/DDO154_R_ICL001.FITS)
images reside in /home/kjhan/BackUP/rar/data/littlethings/ddo154/.
The local SHA-256 manifest includes both moment-zero maps for comparison.
The cube files total 918601920 bytes and stay outside Git.

The [header audit](headers.json) used the --headers-only option of
[ddo154_cube_noise.py](../../tools/ddo154_cube_noise.py). Both FITS files
passed Astropy verification and the last extension ends at the file
boundary. The two 1024 by 1024 sky grids coincide with the existing
moment maps. The restoring beams agree separately with the associated
maps. Both cubes have 108 planes in Jy/beam and identical velocity
coordinates. Preserve the original FELO-HEL and VELREF 2 metadata.
Astropy translated the legacy spectral coordinate to VOPT-F2W and
reported BARYCENT. Use the same conversion for both cubes. No additional
frame conversion was applied. The archive gives no independent AH656
measurement here.

## Paired noise check

The optional Grammar job ddo154_cube_noise.sbatch REV reads both
weightings from a shared central 512 by 512 pixel area. Keep the
high and low sides separate at absolute offsets of 90 to 115 km/s
from the reference channel at 375 km/s. The intervals are candidate
line-free channels. Check means and RMS per channel for contamination
before adopting a noise model. No brightness cut enters the selection.

Subtract one spatial mean per channel and weighting. Retain zero-lag
cross correlations separately by channel. At positive offsets report
normalized inner products over overlapping samples only, with the
earlier or lower index on matrix rows and shifted index on columns.
Both matrix axes follow natural then robust order. Test lags 1 to 4
in channel index and 1, 2, 4 and 6 pixels along each image axis.
Channel index increases toward lower velocity. No periodic wrapping.

The check can identify shared noise and differences between spectral
sides. No mask reconstruction, rotation fit or inference on gravity
is included. Even apparently clean channels cannot on their own
establish the covariance of masked velocities in emission channels.
See the [map inventory](../ddo154_littlethings_inputs_20261202/README.md)
for common visibilities and limitations of the released masks.
