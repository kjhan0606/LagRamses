# First negative cell in the LCDM work replay

Grammar 1780161 used build 1780151. It completed ten updates, then
failed the original exact text comparison. Differences occur before
the local trials, including step 4 on rank 1. Audit 1780207 compared
70 records on each of eight ranks with the parent 1780046. All integer
fields matched exactly, including counts and worst cell IDs. The
largest relative differences were 9.73e-11 for printed internal
energy diagnostics and 4.99e-15 for work and impulse. The audit
requires relative errors below 1e-8 with zero absolute tolerance.
It does not establish bitwise equality of complete states.

On rank 4, step 9, cell 1063558 starts at 1.96571e-14 in code units.
The diagnostic matches the five conserved input values and passes
the original neighbouring cells through the compiled solver. Only the
ordinary call advances the simulation. All trials include the initial
half-kick work. These are alternative single updates from one state.

| Reconstruction | Fraction of step | Internal energy density |
|---|---:|---:|
| Minmod | 1 | −1.17494e-14 |
| Minmod | 1/2 | 4.24593e-15 |
| Minmod | 1/4 | 1.20240e-14 |
| Zero slopes | 1 | 2.61606e-14 |

For momentum p, density rho and velocity v after the initial half
kick, each directional contribution is ΔE − v·Δp + |v|² Δrho/2.
The exact remainder is −|Δp − v Δrho|² / [2(rho + Δrho)] using
the summed increments. For the full minmod step the three linear
terms are −2.032e-15, −5.116e-15 and −2.404e-14. The remainder
is −2.142e-16. The z flux dominates this example. A positive
half step does not establish positivity for two successive half
steps or for other cells. Zero slopes also change numerical diffusion.
