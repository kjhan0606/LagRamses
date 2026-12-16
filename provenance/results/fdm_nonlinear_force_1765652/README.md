# Generated FDM force harmonics on two uniform periodic meshes

Grammar 1765652 reached the same scale factor 0.0122774244052339 in
66 synchronized gas and wave steps for each of the positive and
negative initial amplitudes on 64³ and 128³ cells. The verifier
checked conserved masses, the shared clock, the endpoint, and the
[retained snapshot sizes](snapshot_bytes.txt). The run wrote eight
snapshots without backups and completed in 34 min 5 s.

Subtract the initial even part of each generated complex mode vector
from its final even part. Normalize its norm to the norm of the final
odd seed force. The [registered calculation](convergence.json) yields
0.0107551 per cent at 64³ and 0.0113862 per cent at 128³. The strongest
generated mode is the sum (2, −3, 14) in both cases. The norm of the
64³–128³ complex vector difference is 7.7419 per cent of the generated
128³ vector, measured across all nine harmonics. The corresponding
initial even force is below 7e-16 of the final seed force.

The ±1000 seed amplitudes are a controlled, enlarged perturbation.
The result resolves a nonlinear signal at these two grids. A second
amplitude and independently reduced timestep would test the quadratic
scaling and temporal bias of this diagnostic. The result does not
validate nonlinear force accuracy in a relaxed FDM galaxy or across a
coarse-to-fine interface. [Gas and wave source decomposition](../fdm_nonlinear_sources_1765717/).
