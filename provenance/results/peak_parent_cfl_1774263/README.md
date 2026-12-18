# Courant bounds in the failed 256³ QUMOND replay

Grammar 1774263 read the 16 rank logs from 1773663. The maximum upper
bounds for the gas and gravity criteria were 0.09395 and 0.22642
(rounded up), respectively. Both stayed below 0.4. The cell on solver
rank 13 at local index 397413 supplied the lowest post-transport internal
energy density on steps 260 through 311. The last index comes from the
independent negative-cell event, since the old summary reset its index
on negative states. The mesh had no refinement or remapping.

For a uniform unit cube with N cells, the published volume RMS force
times sqrt(N) bounds the largest Euclidean acceleration G. The one-norm
is therefore at most A = sqrt(3) G. The script matches each published
force to the start time of its step. It sums three separate directional
maxima of |v_i + g_i dt/2| + c_s to obtain P. The largest pre-predictor
wave speed in cmpdt is at most S = P + A dt/2 by the triangle inequality.
A relative margin of 1e-8 covers rounding of the logged values.

The gas criterion in godunov_utils.kjhan.f90 follows from the positive
root of a quadratic. With h the cell width, the bound used here is
(dt S + dt² max(A, 1e-4 S²/h)/2)/h. The second term includes the lower
limit on the acceleration ratio. The separate gravity condition in
qumond_composite_runtime.f90 uses dt sqrt(G/h). These are conservative
bounds for this gas configuration. Neither implies positive internal
energy under second-order reconstruction or time-step convergence.
