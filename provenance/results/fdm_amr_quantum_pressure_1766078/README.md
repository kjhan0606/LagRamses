# Coarse HJM quantum pressure on the matched L6–L7 patch

Grammar 1766078 reran the synchronous base-64 HJM–wave history
with the same solver binary, ICs and effective namelist as
the corresponding Grammar 1766056 control, changing only
`fdm_hjm_qp` from false to true. The runtime reported
`qp on fluid=T` and a curvature gate of 0.5. The two HJM
histories have exactly equal initial gas and FDM density
arrays after conservative deposition on the comparison mesh.
They accepted the same 13 parent intervals and one wave
interval per parent interval. Both reach scale factor 0.0101.
The maximum relative global mass drift with quantum pressure
enabled is 7.78e-16. The prior wave-control comparisons
reproduced exactly.

| Region | QP-on minus QP-off final force RMS / finest all-wave final force RMS | QP-on minus QP-off force-change RMS / finest all-wave force-change RMS |
| --- | ---: | ---: |
| Fine interior | 1.25e-11 | 1.67e-10 |
| Fine interface | 2.96e-10 | 3.49e-9 |
| Coarse interface | 5.01e-10 | 2.46e-8 |
| Coarse exterior | 2.50e-10 | 1.27e-8 |

The synchronous HJM–wave and all-wave histories at base 64
still differ by 2.57 per cent on the fine interface and 0.322
per cent on the coarse interface at the final epoch. Enabling
the coarse quantum-pressure term did not change either
discrepancy at the quoted precision. The result bounds the
effect of this implementation on the registered smooth
periodic test. The HJM quantum-pressure stencil mirrors
the central value at refined neighbors. The experiment does
not test a cross-level quantum-pressure stencil or bound the
effect in strongly nonlinear halo cores.

Slurm reported exit 0. Both input and output checksums passed.
The run wrote two 67571168-byte HDF5 files and zero backups.
[Force comparisons](controls.json) include the full field
and both Fourier cuts.
