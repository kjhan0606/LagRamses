# G451 QUMOND initial guesses after mesh refinement at redshift 39

Grammar job **1921579** is waiting for an allocation. It measures the
cost of rebuilding the two potentials as the mesh changes in G451.
The [earlier 16-rank integration](../g451_regrid_1860437/) reduced the
elapsed time by 24 per cent at redshift 58.83. The [verified restart
log](submission/reader.txt) at redshift 39 shows two mesh changes in
two steps. The time saved at this later epoch on 64 ranks is unknown.

The job reads the [L12 checkpoint](../g451_z39_validation_1910324/)
from job 1910324. It uses the QUMOND solver from release 1916390,
which incorporates the cooling and stellar birth updates for future
L13 restarts. We applied the previously tested change to the initial
guesses and checked that the resulting Fortran source is identical
to the runtime at revision 9fb9539ea. A trial build linked successfully
and reproduced the checksums of 269 unaffected object and module files.
The [compiler](submission/compiler.txt) and [build hashes](submission/binaries.sha256)
refer to this rehearsal. The job builds again in isolation.

Both solvers advance the same gas through steps 779 to 781 with
identical [inputs](effective.nml). They run on the same allocation,
first in the order reference and candidate, then in reverse. The
comparison excludes the first update of each run from the timing
ratios and checks CPU placement on every rank. We require matching
mesh histories, step times and sample locations. At each sampled
epoch we compare acceleration and density in the box and separately
in the 2,015 original parent cells of G451. The maximum vector
difference divided by the rms reference acceleration and the relative
rms density difference must each be at most 1e-7. Each Poisson solve
must meet the original relative residual tolerance of 1e-9. The
[tests](submission/tests.txt) use synthetic logs. A successful replay
would test the initial guesses in pre-stellar gas. It cannot establish
absolute force accuracy at refinement boundaries or validate later
evolution with stars and black holes.

The [queue record](submission/queue.psv) places this job below the two
production integrations. Each of 64 tasks requests 6 GiB. The time
limit is 70 minutes. The [storage policy](policy.txt) allows zero new
snapshots or backups. The staged job matched the script stored by
Slurm. Its [revision](revision.txt) and [submission](submission/command.txt)
are archived along with [checksums](registration.sha256). The archived
command omits a trailing space and the compiler record omits its final blank line.
The [test-only reservation](submission/normal-nice-preflight.txt)
was a scheduler forecast. Only job 1921579 was submitted. Neither
production executable nor its dependencies changed.
