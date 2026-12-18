# Two-step HLLC instrumentation check

Grammar build 1773640 relinked one object. Job 1773645 finished the
two hydro steps but invoked the metal-layout tool during postprocessing.
Job 1773653 checked its existing logs with the original parent checker.
The mass, energy, force and solver summaries agree with 1772901. Both
stages recorded 16,777,216 cells per step, with positive minima and no
initial pressure floor crossings. The test wrote no snapshots or backups.

Stage 0 samples the raw state after reverse flux exchange. Stage 1 follows
the old-field half impulse. The third minimum in each stage-0 log record
assumes the same fluxes with work evaluated at the old momentum. A split
HLLC update could change the reconstructed fluxes. Only the first two
minima measure actual states. The early steps cannot identify the cause
of the negative energy in 1772914.
