# Gas and total acceleration in the uniform parents near z = 49

Grammar 1775984 compared the same comoving positions at a = 0.0200071573.
The code reconstructed the LCDM density using all 16,777,216 equal-mass
particles with periodic cloud-in-cell assignment and the saved gas.
It solved for gas and CDM separately and added their vector fields.
The QUMOND reference comes from ../peak_epoch_tidal_1775951. Both
comparisons use the same centred two-point derivative of the potential.

## Timing check

Job 1775970 found a 16.85% RMS difference relative to the force from the
checkpoint potential. The marker certifies the potential for a warm start.
In executable revision 7d29fe97, patch/lagRamses/amr_step.jaehyun.f90
calls dump_all before rho_fine and the gravity solve. See clock.txt for
the order of the last two solves and the output. The native energy uses
a fourth-order gradient in patch/cuRamses/force_fine.kjhan.f90.

| Field | Recovered potential energy | Log |
|---|---:|---:|
| Checkpoint, step 6 | -1.27884e-8 | -1.28e-8 |
| Recomputed from step 7 matter | -1.61520e-8 | -1.62e-8 |

Both agree to the printed precision. This checks the integrated energy.
The snapshot does not contain the post-output potential for a pointwise
comparison. Use the recomputed force for the endpoint.

## Interpretation

The QUMOND to total LCDM RMS acceleration ratio is 0.3903 across the box.
At six pilot sites, subtracting the vector mean separately in each
two-cell-radius sphere gives ratios of 0.0395 to 0.0932. Each radius
is in units of 100/256 comoving Mpc/h. Columns 3 to 6 in sites.tsv are
RMS accelerations in m/s² after this subtraction. The last column
quantifies the difference from the earlier warm-start field.

These ratios compare different evolved density fields and cosmological
backgrounds. The ratio of 7.154 in the QUMOND reference instead holds
its own gas fixed and switches the force law. The two diagnostics answer
different questions. The initial power spectra, step sizes and selected
positions matter. Test temporal convergence before using the spatial
differences quantitatively. These are early gas environments, with no
galaxy identification or rotation curve measurement.
