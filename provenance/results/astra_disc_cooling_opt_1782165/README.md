# Native cooling limit and failure propagation

Grammar 1782165 completed in 18 seconds on grammar014. The isolated
84775707 build recompiled the four affected translation units and linked
against remaining archived objects from 1781639. GPFS retains full build and
run manifests at /gpfs/kjhan/RAR_QUMOND/runs/astra_disc_cooling_opt_1782165.
The earlier limit-only test 1782144 completed on grammar010. The first
instrumented build 1782160 failed at compile time because an unrelated eEOS
loop contained a stray guard. Revision 84775707 restores that loop.

One MPI rank ran the small LCDM disc deck of 1782063 without dumps. The
default still permits 500 iterations. The first failing batch matched the
earlier 501st attempt. The main thread now reports the failure and requests
MPI_Abort with code 93 after leaving the OpenMP sweep. A failed batch
returns before consuming its invalid output. This path aborts the job and
does not roll back prior successful batches.

Setting cooling_extended_iterations=.true. in PHYSICS_PARAMS raised the
native limit to 1024. The run completed at printed a=0.03015 with 22 cell
updates exceeding 500 iterations at step 3, level 5. All printed Main/Fine
step records matched the earlier opt-in run 1782144. Counts represent local
updates per sweep and can include repeated cells across time.

Two ranks with one thread each on one node replayed the captured state.
Both returned T/mu=7953.407255490696 K at varmax=256. Four separate
negative controls changed only rank 1. Raising varmax to 1024 forced failure
on attempt 1025. A negative temperature, a quiet NaN, and a synthetic
overflow in the rate scale forcing zero progress were also rejected.
The probe calls the same native solver and abort routine, with rank 0
waiting at a barrier. Each negative control logged MPI_Abort on rank 1 and
returned a nonzero launcher status with no successful completion.

See ../astra_disc_cooling_1782063 for the 558-iteration single-cell result
and its 0.212% sensitivity to temporal subdivision. Raising the cap keeps
the rate law, internal integration and interpolation for valid states.
It does not establish timestep adequacy. Compare coupled hydrodynamics at
the same final expansion factor with a halved step limit before using these
runs for accuracy claims. Multiple threads, inter-node MPI, QUMOND,
full physics and production zoom convergence remain untested here.
