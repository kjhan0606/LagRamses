# Local gas expansion in the G451 zooms

## From peculiar velocity to physical expansion

The [velocity test on the periodic grid](../g451_velocity_box_1891042/)
found a large relative discrepancy in a weak band of initial modes.
Here we test the local gas flow on the finest common grid. Define

$$
C=-\frac{\nabla_{\bf x}\cdot{\bf v}_{\rm pec}}{aH},
\qquad \frac{1}{V}\frac{dV}{dt}=H(3-C)
$$

for comoving coordinates $\bf x$ and a small volume moving with the
gas. Positive $C$ means convergence relative to the cosmic expansion.
Physical volume decreases only for $C>3$. Local convergence does not
require binding, star formation or rotational support.

The [density history](../g451_matched_density_1890562/) identifies
2,014 complete parent cubes common to the initial conditions, three
matched redshifts and the later QUMOND output. Each parent contains
$16^3$ fine cells. We evaluated centred differences at the same
6,729,600 locations with neighbours at offsets of one, two and four
cells along all three axes. We used the adjacent parent where needed
and discarded stencils crossing the sample boundary. The centres
sample one environment selected in the collisionless ΛCDM parent.
The cells are spatially correlated.

At redshift 99 the velocities come directly from the GRAFIC files.
For later epochs we used the momenta divided by the density on
active level 12 leaves. We verified the tracer cut, the recorded
physical units and the mean, peak and dispersion of the density in
all common cells. Each normalization uses the expansion of the
respective zoom. Varying the spacing of the difference estimates
tests the scale dependence on one mesh. A convergence study of the
hydrodynamics would require simulations at several resolutions.

## Comparison with the transfer function before evolution

We reconstructed the QUMOND peculiar velocity from the original
white noise and the original signed baryon velocity transfer. We
evaluated modes through $|\mathbf j|=32$ at the fine cell centres.
The prediction and the actual GRAFIC field use the same spatial
differences and the same expansion rate. We also repeated the sum
through $|\mathbf j|=8$ to isolate the weak band in the prediction.

| Offset in cells | Predicted rms C | rms difference | Difference / predicted rms | rms of added waves | Sign changes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1.90213e-4 | 2.87951e-8 | 0.01514% | 5.61338e-9 | 0 |
| 2 | 1.90212e-4 | 2.77300e-8 | 0.01458% | 5.61241e-9 | 0 |
| 4 | 1.90211e-4 | 2.72061e-8 | 0.01430% | 5.60856e-9 | 0 |

The initial divergence agrees in sign throughout the sample, yet the
rms difference at one cell is 5.13 times the predicted rms from
$8<|\mathbf j|\le32$. Rounding the predicted velocities to single
precision changes $C$ by an rms of $1.74\times10^{-9}$ at one cell.
The zoom contains modes above 32 and uses a different spatial solver.
The residual cannot separate the two contributions. The 39.1 ratio
on the periodic base grid concerns **velocity within a band**. The
0.01514 per cent here concerns **total local divergence relative to a
truncated prediction**. Neither measurement calibrates errors in the
later collapse time.

## Evolution at fixed comoving positions

Each row uses the one-cell offset on the common set of centres. The
percentage counts the volume with positive $C$. No centre has $C>3$
in either simulation at any measured epoch or offset.

| Redshift | ΛCDM positive | QUMOND positive | ΛCDM max C | QUMOND max C |
| ---: | ---: | ---: | ---: | ---: |
| 99 | 60.81% | 0% | 0.6441 | −0.0001534 |
| 84.471 | 62.14% | 0% | 0.6224 | −0.001335 |
| 71.082 | 62.27% | 0% | 0.7778 | −0.003403 |
| 58.832 | 61.55% | 0% | 1.0915 | −0.007448 |
| 48.982 | pending | 0% | pending | −0.01436 |

At redshift 58.832 one fine cell spans 151 proper pc. Using offsets
of two and four cells raises the ΛCDM fraction to 62.13 and 63.30
per cent. Using all 7,816,290 centres with valid immediate neighbours
instead gives 58.56 per cent. QUMOND gives zero in every selection.
The ΛCDM fraction depends on the stencil and the sampled volume.
The difference between the models already exists in the initial
conditions. The target provides no population constraint on disc
formation and no isolated measurement of the force law.

## Provenance

Grammar 1891137 stopped at the first checkpoint comparison because
the nominal cosmological parameters omit the rounding of the input
header. The revised [analysis](../../tools/g451_compression.py)
checks the nominal cosmology separately and uses the measured values
after comparing the binary header and text record to relative
tolerance $10^{-12}$. Grammar 1891173 completed in 153 seconds.
The [results](compression.json) give both selections and the
[manifest](snapshots.txt) identifies all seven snapshots. The
workflow checked all checkpoint digests and produced no dumps.
