# Native FDM AMR clock and initial reflux reproduction

The archived continuum binary at `d4d6f07d` ran the same three signed
GRAFIC modes used in the uniform FDM test. These short reproductions
evolve gas and FDM without particles, cooling, star or AGN sources,
dust, or radiation. They use no snapshots or backups.

Grammar 1765754 reached both level drivers, but the entire coarse
mesh had children. The four coarse steps completed in both the
all-wave and the HJM–wave modes before the runner declined to
classify that topology as a partial hierarchy. The
[clock records](full_l7_clock.txt) show that both levels requested
zero FDM time on their first step, while gas took
0.0555622973670725 code-time units. There were eight mismatches in
each case, one for every level call. These runs show the clock defect
but do not test transport across a mixed-resolution boundary.

Grammar 1765759 used a fixed central patch with 4096 L7 octs.
The first all-wave coarse FFT drift stopped in reflux with covered
parent density 5.79e-31 before the drift and 1.22e-30 after it.
The [log excerpt](partial_l7_reflux.txt) includes the positive
total leaf mass and the failure. Both GRAFIC wave initializers
previously assigned only leaf values. The all-wave coarse FFT also
reads covered parents before the first restriction, which exposed
this separate initialization defect. The partial test stopped
before the HJM–wave branch ran.

Revision `e7cf560e` supplies the same base GRAFIC density and phase
to both leaf and covered cells in the replicated and distributed
initializers. Only leaf volumes enter the mass sum. Grammar build
1765768 and dependent no-output reproduction 1765770 are registered.
The independent clock defect remains. Once the two-level reproduction
can proceed, validate a shared accepted interval before attempting
a true subcycling repair or drawing a coarse–fine transport conclusion.
