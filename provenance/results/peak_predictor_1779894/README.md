# Diagnostic isolation of the gravitational predictor

Build 1779894 uses the objects of the five-stage diagnostic 1779808.
The Intel compiler exhausted memory in attempts 1779872 and 1779883
to recompile the entire MUSCL source. This build instead redirects the
external unsplit_ reference in a private copy of godunov_fine.kjhan.o
to peak_unsplit_. The build checked that the caller's .text bytes did
not change. The wrapper calls the original unsplit_ with a zero
acceleration array. In this source gravin enters the velocity predictor
in ctoprim. Poisson solves and explicit gravity kicks are unchanged.

Use one OpenMP thread and verify PEAK_ZERO_PREDICTOR on each rank.
This intervention measures the sensitivity of the flux calculation.
It is not a proposed time integrator. The binary and objects remain
in /gpfs/kjhan/RAR_QUMOND/builds/peak_predictor_1779894.
