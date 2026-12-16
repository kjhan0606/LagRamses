# Uniform-grid Schrödinger–Poisson reference for the FDM patch histories

Grammar 1766179 ran a periodic 128³ uniform wave and gas
reference with the same GRAFIC modes and the same accepted
13 parent intervals as the archived AMR histories. The
run used the same executable as the pair of base-64
all-wave transfer controls. It had no refined grid and
used the uniform FFT kinetic integrator. For all five
histories the gas and FDM clocks agreed and the final
scale factor was 0.0101. Slurm reported exit 0 and input
and artifact checksums passed. The two HDF5 dumps total
973282240 bytes. No backups were written.

The comparison projects the AMR leaf densities to the
uniform 128³ analysis grid and reconstructs acceleration
with one periodic Poisson operator. The table gives RMS
acceleration discrepancies relative to the uniform run's
final RMS in each region, using the geometry of the AMR
patch as a mask on both calculations.

| AMR evolution | Fine interior | Fine interface | Coarse interface | Coarse exterior |
| --- | ---: | ---: | ---: | ---: |
| Native all-wave, base 64³ | 7.403% | 7.516% | 1.159% | 0.809% |
| Patch-uniform all-wave transfer, base 64³ | 5.950% | 6.542% | 1.202% | 0.809% |
| Native all-wave, base 128³ | 7.596% | 8.631% | 0.542% | 0.030% |
| Synchronous HJM–wave, base 64³ | 4.722% | 5.091% | 1.044% | 0.808% |

The native and modified base-64 histories start with
identical acceleration differences from the reference.
At the fine interface this initial discrepancy is
0.906 per cent. The discrepancy in force change between
the initial and final epochs, divided by the uniform
final force RMS, is 7.479 per cent for native transfer
and 6.473 per cent for the patch-uniform probe. The
latter therefore reduces the evolved discrepancy as
well as the final discrepancy in the refined region.
The final discrepancy grows slightly on the coarse
side of the interface. The uniform transfer is a
nonlocal diagnostic.

The native base-128 history begins within 0.021 per
cent of the reference on the fine side of the
interface and ends 8.63 per cent away there. Increasing
the AMR base resolution reduces the exterior discrepancy
but does not reduce the interior and fine-interface
discrepancies in this test. This provides a control
without coarse–fine coupling. It does not certify
the 128³ reference as a continuum solution or quantify
errors in a galaxy's circular speeds.

[Diagnostics](reference.json) give raw and normalized
norms, two Fourier cuts, and mass checks. Each
discrepancy in acceleration change can also be
normalized by the change in the reference, which
is small over this short integration interval.
