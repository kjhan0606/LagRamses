# Jeans pressure test on the ordinary Newtonian CPU branch

Grammar build 1751336 completed in 351 seconds. The pinned source was
9caad93. Both runs used the same enforcement ledger. The proper variant
also used g434_jeans_proper.patch. Planned and actual commands matched.
The two binaries, cooling objects and physics sources passed their
respective manifest checks in /gpfs/kjhan/RAR_QUMOND/builds/g434_jeans_1751336.

## First attempt at z = 49

Job 1751368 failed. The legacy branch stopped at the first cooling visit
to L5 with eight cells still active after 500 iterations. A Fortran STOP
returned without the normal completion marker. The runner rejected the
case and never started the proper branch. Both effective namelists were
identical. The archive retains one copy and the original launch paths.
No completed thermal cycle or paired result can be inferred from the log.

## Two cooling steps at smaller Courant factor

Grammar 1751376 completed both cases in 7 seconds. The only input
change from 1751368 was a Courant factor of 0.004 in place of 0.4.
Both runs used identical decks, FFTW on L3, fixed refinement through
L5 and the original cooling solver with a four-cell Jeans criterion.
The source change combines a proper length conversion, a density
conversion and a gamma convention. Separate effects remain unresolved.
This Newtonian gas test contains no CDM, stars, AGN, dust or RT.
Both input and result hashes passed. No snapshots or backups appeared.
Absolute launch paths are in step_1751376/output_policy.txt.

At a = 0.02, the first enforcement reached 448, 504 and 64 cells on
levels 3, 4 and 5 in each run. The printed startup coefficient fell
from 5.265e-5 to 5.250e-7. The volume-weighted change in added energy
(proper minus legacy) was -5.252530486875029e-5 in code units.
Both implementations reduced the sum of local momentum magnitudes
by identical nonzero amounts on every level. The largest contribution
was 9.494248166e-5 on L3. Neither Mach limiter fired at the first call.
The ledger measures a sum of scalar losses, not a net momentum vector.

The first proper-time intervals were 1.0522e12 s for legacy and
1.0552e13 s for proper. Subsequent states differ in physical time.
The initial enforcement is the only matched-epoch comparison.
The two-step pass does not justify the original Courant factor or
either pressure prescription for galaxy evolution. Check momentum
retention before applying any positive floor to rotation curves.
