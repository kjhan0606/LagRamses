# DDO 133 projection of synthetic circular velocities

Grammar job 1753429 ran [the projection code](https://github.com/kjhan0606/LagRamses/blob/2ada3df0b8ead523bd1f6c5699d3024759f572cf/provenance/tools/ddo133_weights.py)
on grammar015. The [image inventory](../ddo133_public_inputs/README.md)
records the two H I restoring beams. The [20 response checks](products/weights.csv)
cover four geometries and five smoothing prescriptions.

For a thin disc at fixed inclination, each emitting pixel contributes
a line of sight velocity proportional to the circular speed times
sin(i) cos(phi). We used positive intensities from the robust moment
zero map at 51,642 pixels. At every sampled position we divided the
beam weighted first moment by the beam weighted intensity before
fitting the cosine coefficient and dividing by sin(i). The code
checks the result against a direct convolution of a synthetic velocity
field with an additive constant. All sampled positions had coverage.

The six ring radii run from 110 to 165 arcsec with 11 arcsec spacing.
The robust and natural beams use their released elliptical Gaussian
covariances, truncated at five Gaussian standard deviations.
The robust tracer image already contains the restoring beam. A test
with the covariance difference between natural and robust beams
measures the sensitivity to additional smoothing. Two tests use
uniform brightness on a grid with 1.5 arcsec pixels. The tests give
no estimate of intrinsic sub-beam structure. The kernels describe
synthetic first moments. The published rotation speeds come from
[a separate fit to the spectral cube](https://arxiv.org/html/1611.03865#S3).

The full manifest covers the 20 transfer matrices on GPFS under
`/gpfs/kjhan/RAR_QUMOND/analysis/ddo133_weights_1753429/products`.
Each archive holds the contributing disc coordinates in arcsec and
the linear map from intrinsic speeds to six fitted speeds for 256,
128, and 64 azimuths per ring. To verify the local subset, run
`grep -v '.npz' artifacts.sha256 | sha256sum -c -` in the current directory.
