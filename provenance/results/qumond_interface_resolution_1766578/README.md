# Resolution of QUMOND force residuals at fixed AMR interfaces

Grammar job 1766578 used the same executable and low-pass baryon-only
GR initial field as job 1766497. Both employ a fixed central
quarter-box refinement region at z = 49, a zero external field, and
adiabatic gas. The low hierarchy has 16³ base and 32³ fine cells.
The higher hierarchy has 32³ base and 64³ fine cells. The shared 32³
density and three velocity files are byte identical. The refinement
mask marks the same physical quarter-box at both resolutions.

At each of 384 and 1536 equally sized fine subfaces, respectively, the
diagnostic subtracts the same 128³ sampled spectral reference averaged
over each native leaf. It then differences the fine and coarse
residual vectors. The table divides the RMS vector jump by the
reference RMS over the paired subface endpoints.

| Field | 16³ / 32³ hierarchy | 32³ / 64³ hierarchy |
| --- | ---: | ---: |
| Newtonian | 3.056% | 1.399% |
| QUMOND | 3.494% | 1.477% |
| QUMOND minus Newtonian | 3.508% | 1.480% |

Changing the nonlinear spectral sampling from 64³ to 128³ changes the
fine-hierarchy QUMOND jump by 0.0151% of its reference RMS. The
corresponding value on the coarse hierarchy is 0.0216%. These are
reference sampling sensitivities and do not bound continuum error.
The parent density contains modes through magnitude seven. The result
does not test the accuracy of unrepresented initial modes.

Job 1766533 measured the higher hierarchy first. Job 1766578 repeated
the run and produced a byte-identical summary after a periodic slab
regression checked both grid levels, all three axes, shuffled leaves,
face orientation and completeness. Both completed with exit code zero
and verified their input and output manifests. Both used one Grammar
CPU, 8 GiB, and a 20-minute limit. No full snapshots or backups were
written. The first submission, 1766517, stopped before execution
because the launcher overwrote the Intel runtime library path. The
launcher was corrected before the successful jobs.

This initial fixed-grid comparison combines source averaging, force
reconstruction, native discretization and reference sampling. The two
resolutions establish a decrease for the tested field and patch, without
establishing asymptotic order or the accuracy of a time-evolving galaxy.
