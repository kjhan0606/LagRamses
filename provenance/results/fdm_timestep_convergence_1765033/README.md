# Extended timestep refinement of the FDM density-convention force difference

Grammar job 1765033 completed in 68 seconds. The job added 33-step
and 66-step variants for each convention and reused the verified
[9-step and 17-step runs](../fdm_timestep_convergence_1765032).
The original 2-step endpoints anchor both ladders. The shared
endpoint is \(a=0.012277424405233894\), or \(z=80.450308\).
The gas and wave timesteps agree in both density conventions
at every resolution. Both checksum manifests passed.

The reconstructed endpoint force changes by 0.01357 per cent
between 17 and 33 steps and 0.006874 per cent between 33 and 66
steps, using the finer synchronous force norm. The last two
changes nearly halve as the maximum timestep halves. The
coordinate-count case gives the same trend to the quoted precision.
These changes are differences between finite resolutions and
do not give a rigorous continuum error bound.

The coordinate-count minus synchronous force norm is 0.032298
per cent of the synchronous norm at 66 steps, 4.70 times the
last timestep difference for an individual model. Comparing
the full difference vectors from 33 to 66 steps changes the
vector by \(1.30\times10^{-8}\) of the total synchronous force
norm or \(4.04\times10^{-5}\) of the density-convention difference
norm. The vector and its norm are therefore stable in this
temporal refinement of the prescribed \(32^3\) calculation.
The test holds the input velocity fields fixed and does not
choose a physical nonlinear density convention or measure
spatial force convergence.
