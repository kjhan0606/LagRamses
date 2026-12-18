# Velocity jumps at coarse and fine grid interfaces

Grammar 1782423 compared the raw LCDM gas velocities in 1782392 with
the momentum-adjusted payloads in 1782422 on the step-8 pilot mesh
1776625. The first momentum preparation 1782399 stopped because it
omitted the density multiplier used by the reader. The corrected
calculation uses the namelist baryon density divided by the GRAFIC
single-precision matter density. It applies one constant velocity
offset across all levels.

The audit checks uniqueness of parent grid keys, equality of refined
cell keys and child grid keys, unit leaf volume and agreement with the
leaf masks used in the momentum calculation. It pairs each coarse leaf
with the four fine leaf neighbours on each coarse face. The six interface
counts sum to 973320 fine faces, matching the QUMOND flux ledger count
in 1781302. Equal counts alone would not verify identical coordinates.

For each velocity component we compare the fine-minus-coarse difference
before and after the shift. Every change is within the sum of the two
float32 half-spacing bounds plus 1e-13 km/s. The largest component change
is 1.90735e-6 km/s. The norm of the change divided by the original jump
norm ranges from 1.27e-7 to 6.43e-7. The original jumps include physical
spatial gradients. This test checks the additional jump due to the shift.

The calibrated step-8 topology check 1782426 depends on 1782177.
The separate pre-force reader check 1782424 tests the actual starting
hierarchy. This audit does not establish force accuracy, time evolution,
or a physical relation between the exchanged velocities and density.
