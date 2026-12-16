# Transverse HJM ghost reconstruction at the fine-cell centre

Grammar build 1766478 used lagRamses revision e206baa2. The two-rank
topology and mass-transfer gate 1766480 completed in 38 s without
snapshots. The full calculation 1766481 completed in 5 min 8 s and
saved one final snapshot at scale factor 0.0101 with no backups.
Both jobs passed their checksum checks.

The HJM ghost reconstructs density and unwrapped action at the
physical fine-cell centre. It retains the existing normal blend
and adds centred transverse slopes from the uncovered exterior
coarse cell. The exterior samples use the same time predictor
fraction. The covered father still supplies the restricted
state from the start of the fine substep. The selected option
checks stencil availability, smooth unwrapped phase, positive
density, and affine recovery before the solve. The same
reconstruction supplies the CN right-hand side and the
midpoint mass credit. The calculation exercises 4,096 faces
in each of six orientations per half drift and 6,144 remote
parent faces. The maximum absolute half-drift mass closure
error divided by the unsigned flux is 1.05e-9.

The full test reuses the archived initial density from the
identical configuration and accepts the same 13 parent intervals
as job 1766416_2. The mass difference of the total wave across
the simulated interval is -8.48e-16 in code mass units.

| RMS difference from uniform 256 cubed | Normal-only ghost | Transverse ghost |
| --- | ---: | ---: |
| Final force on the fine side of the interface | 0.589317% | 0.589309% |
| Force change on the fine side of the interface | 0.473721% | 0.473714% |
| Force change in fine interior | 0.507434% | 0.507434% |
| Force change near MPI split within the fine-interface band | 0.627115% | 0.627110% |

The percentages use the final uniform RMS force in each region
for normalization. Force change subtracts the shared initial
field. The measured transverse correction leaves the residual
essentially unchanged. The missing transverse slope alone is
therefore a weak explanation for the force difference in this
fixed-patch experiment. Potential follow-up comparisons can
separately vary the wave initial density and phase sampling,
the stage used for the covered father, and the normal boundary
coupling. The transverse reconstruction remains opt-in and the
evidence applies to the stated smooth fixed periodic geometry.
