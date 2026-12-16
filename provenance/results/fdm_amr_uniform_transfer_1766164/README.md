# Patch-uniform FFT mass transfer as an all-wave diagnostic

Grammar 1766164 compared a same-binary native all-wave run
with a patch-uniform amplitude rescaling probe at base 64³.
CPU build 1766160 used revision `a71c675c`. Both cases
reused the fixed physical mask and initial density and
velocity inputs. Their gas and FDM clocks agreed for all
13 parent and fine intervals, and they reached scale
factor 0.0101. The native run reproduced the archived
all-wave density within the registered tolerance.

The native update assigns each covered parent's post-FFT
density ratio to its own children. The probe applies a
common multiplicative amplitude factor to the fine patch.
It targets the total post-FFT mass of the covered parents.
The probe then matches each covered parent's density to
the corresponding child mass while keeping the computed
parent phase. The uncovered coarse cells and fine CN
boundary condition retain the native update.

In the first half-drift, the native and uniform variants
transferred −1.92540744e-9 and −1.92540741e-9 code mass units
into the fine patch. The equal-state net difference was
3.12e-17. The L1 difference in where the mass was assigned
was 4.37e-9. The largest per-drift residual between the
uniform target and the resulting patch mass was 7.81e-17.
The final fine FDM mass gains were 2.629843e-7 for native
and 2.629872e-7 for uniform. The total FDM mass drift was
below 2.2e-15 code units in either arm.

| Final reconstructed acceleration comparison | Fine interior | Fine interface | Coarse interface |
| --- | ---: | ---: | ---: |
| Native all-wave versus HJM–wave | 2.890% | 2.573% | 0.322% |
| Uniform transfer versus HJM–wave | 1.297% | 1.539% | 0.314% |
| Uniform versus native transfer | 1.656% | 1.144% | 0.203% |

The reference for each cell of the table is the final
base-128 all-wave acceleration RMS in the same region.
The probe reduces the discrepancy with HJM by 55 per
cent in the fine interior and 40 per cent on the fine
side of the interface. The endpoint result includes
feedback through rewritten covered-parent amplitudes
in later FFT drifts. Smaller disagreement with HJM
does not establish which force is closer to a converged
wave solution. The uniform rescaling does not implement
a local physical flux and is disabled by default.

Astra 6.3 reviewed the diagnostic and requested a
same-state check on the first drift. Slurm reported
exit 0 for the build and experiment, and the input
and output checksums passed. The four HDF5 files total
270284672 bytes. No backups were written.
[Mass and force diagnostics](uniform.json).
