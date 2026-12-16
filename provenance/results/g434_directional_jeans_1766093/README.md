# Sensitivity of the early Group 434 Jeans-length diagnostic to QUMOND

Grammar analysis 1766093 verified the same z = 94.5215 QUMOND state
(job 1764616) and the registered same-initial-condition Newtonian
baryon control (1765503). It matched every oct coordinate and child
flag and used the QUMOND gas state for the sound speed and density.
The local acceleration proxy comes from the Newtonian control at
the common epoch. The two final density-contrast fields differ
and their force fields need not match. No new snapshots were written.

For a short, weak perturbation in a uniform Newtonian background
field, linearizing the quasi-linear flux gives
Gamma(theta) = nu(y) + y nu'(y) cos²(theta), with y = |g_N|/a0.
The conditional Jeans length is the Newtonian gas length divided by
sqrt(Gamma). The parallel and transverse directions bracket this
linear kernel. See [Milgrom (2010), equation 67](https://arxiv.org/pdf/0911.5464#page=18).
The local acceleration proxy uses the gas-only Newtonian run, which
has evolved to a slightly different density from the QUMOND run.
The actual box has zero imposed external field and a spatially
varying self-consistent field.

The Newtonian proxy gives 716,126 leaves below four cells per Jeans
length inside the initial zoom mask (12.4828% of its mass). The
conditional QUMOND estimate counts all 54,902,550 zoom leaves in
both directions, including 54,186,424 level-12 cells. No sampled
Newtonian field vanishes. A hypothetical first refinement of every
selected zoom leaf would take 65,189,187 total owned octs, already
above the registered 40,000,512-oct capacity. This adds one oct
per selected leaf to the 10,286,637 existing owned octs, before
buffers or ghost closure.

The calculation measures sensitivity to local uniform-field
linearization. It does not establish coherence of the actual field
over a Jeans wavelength, identify unstable modes or set a production
refinement target. In an evolving, nonuniform gas the local
approximation and the fixed-state oct count need independent tests.
Job 1766088 exited during CLI parsing. Only job 1766093 carries
the completed diagnostics.
