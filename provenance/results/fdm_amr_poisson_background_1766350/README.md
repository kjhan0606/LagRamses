# Missing FDM background in the fine Poisson source

Grammar job 1766350 checked the saved potential on the 128 cubed uniform
mesh and the aligned fine patch. The interior contains 21,952 cells and
excludes two fine layers from the boundary. We compute the discrete
7-point Laplacian and infer the removed background as
`rho_gas + rho_wave - Laplacian(phi)/(1.5 omega_m a)`.
The potential is saved from the preceding source evaluation, so the
inferred background uses the nearest available saved densities and
the output scale factor. The small scatter and epoch difference
are much smaller than the missing wave background.

| Model | Inferred background | Interior potential RMS after removing the gauge |
| --- | ---: | ---: |
| Composite AMR with parent-wise phase | 0.15542391 | 3.089e-6 |
| Composite AMR with interpolated phase | 0.15542404 | 3.089e-6 |
| Uniform 128 cubed | 0.99999955 | 5.986e-9 |

The uniform mean density includes 0.15492958 in gas and 0.84507042
in the wave. The inferred missing background on the refined patch is
approximately 0.845. Inspection shows that the wave enters the assembled
source directly and bypasses the multipole used to calculate the old
background. The periodic FFT removes the uniform zero mode. The fine
multigrid solve subtracts the stored background explicitly and inherits
boundary values from the coarse solution. A constant source error on the
fine patch therefore produces spatial variation in the potential.

Astra reviewed the correction. Average the assembled source over the
entire periodic base grid after the density communication. Retain the same
background on each fine level. A mean over the refined region would remove
real structure. Keep the existing ordinary gravity source conventions and
verify the correction against the stored fine potential. The analysis ran
in 4 s with exit 0 and created no new snapshots.
