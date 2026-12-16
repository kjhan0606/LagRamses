# FDM force convergence across 32-, 64-, and 128-cubed periodic meshes

Evolution job 1765259 wrote and finalized all eight planned snapshots
of its four new runs before the original postprocessor rejected the
binary32 representation of the initial scale factor. Grammar job
1765264 used the corrected initial-epoch check, verified all four
completion logs and snapshot markers, and read the original files
without repeating the evolution. The measured output sizes are in
snapshot_bytes.txt. The postprocessing receipt and checksums passed.

Both density conventions use the same signed lagCAMB velocity modes
and the same box, axion mass, and physical mode phases across the
three grids. The 32-cubed cases come from job 1765033. The report
reconstructs the periodic Poisson force from each snapshot's saved
gas and wave densities at a = 0.0122774244052339, rather than using
the saved start-of-step force. All six cases use 66 matched gas and
wave steps. The three input Fourier modes account for more than
99.9999 percent of reconstructed force power in all cases. Compute
the comparisons from the complex amplitudes of these common modes.

From 64 to 128 cubed the synchronous force changes by 0.57423
percent of the finer synchronous force norm. The coordinate-count
case changes by 0.57407 percent of its finer norm. The convention
difference has norm 0.032277 percent of the synchronous force at
128 cubed. Thus the last grid change in either absolute force is
about 18 times the convention signal. The paired convention
difference vector changes between 64 and 128 cubed by only
0.06240 percent of its finer norm. The two conventions therefore
share most of the resolution shift, and the paired signal is
stable on this periodic fixture. This does not establish absolute
force convergence at the signal scale, determine the physical
density convention, or validate an evolved galaxy.
