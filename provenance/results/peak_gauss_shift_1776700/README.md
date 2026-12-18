# Uniform acceleration response of the QUMOND monopole

Grammar 1776700 uses 256 pairs sampled without replacement (seed 20261220)
from the 2399 high and low field pairs in 1776671. The original ordering
is fixed. For each position we take the Gaussian-filtered Newtonian gas
acceleration vector (sigma 8 cells) at its centre. We subtract it from
or add it to every Newtonian face acceleration before evaluating the
nonlinear QUMOND flux. The gas distribution and tides are unchanged.
The uniform offset differs by site. This is a set of local counterfactual
calculations, with no common modified cosmological trajectory.

The code verifies the unshifted source against the periodic solve and
the Newtonian monopoles against independent convolutions. The Gaussian
enclosed mass integral of the effective source gives the mean inward
acceleration via Gauss's law. It does not determine the full vector field.
In shift.npz each consecutive pair is high then low. Values are in m/s^2
with rows gas, baseline, subtract and add, at radii 2 and 4 L8 cells.
response.json divides the QUMOND monopole by the Newtonian gas monopole.

| Setting | High median (2,4) | Low median (2,4) | Median paired difference (2,4) | High smaller (2,4) |
|---|---|---|---|---|
| Baseline | 3.845, 3.870 | 5.540, 5.462 | -1.707, -1.662 | 250, 250 |
| Subtract | 6.961, 6.888 | 7.046, 6.880 | -0.052, -0.014 | 138, 129 |
| Add | 2.962, 2.963 | 4.327, 4.309 | -1.359, -1.358 | 252, 250 |

Removing the coherent component largely erases the difference between
the two groups. This is evidence for sensitivity of the numerical QUMOND
enhancement to that component. The filter includes local matter. The
comparison cannot separate an external source from the local contribution
or establish a measurable signal in rotation curves at late times.
