# Native Newtonian force sum and restart in positive-EH BIMOND

Grammar build 1764160 compiled the pinned lagRamses revision
55896e8b297b759811f7ae14f53b4085b6b26640. The dependent job
1764161 evolved 4096 ordinary and 4096 twin particles for four steps
on a periodic 16 cubed mesh and restarted from the second checkpoint.
The final particle state and stored fields agree exactly between the
uninterrupted and split trajectories at the reported precision.
The verifier also exercises the checkpoint identity rejection cases.

The sums of ordinary and twin acceleration agree with the independently
reconstructed Newtonian gravity of the sum of densities. The comparison
evaluates both force fields at the same cell or CIC particle site.
The compact force_sum.json reports the worst relative residual at
each class of sites. The positive-EH periodic test has a maximum
reported relative total-momentum residual of approximately 0.00112.

The run uses the local two-sector particle force on a nonexpanding grid.
It does not provide primordial transfer functions, scale-factor evolution
or baryonic hydrodynamics. In particular, the
[two-wavenumber lagCAMB interface check](../bimond_coupled_1764167/README.md)
does not admit a unique summed acceleration from the endpoint dust inputs
for the tested relativistic basis.
