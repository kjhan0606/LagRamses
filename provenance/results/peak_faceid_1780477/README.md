# Direct sampled MPI face identity check

Grammar 1780477 ran the face-ID diagnostic build 1780475 at revision
9d7af60c. It replayed one step of the periodic 256³ LCDM trial with
eight MPI ranks on one node. The run used the same initial state and
flux-limiter kernel as the ten-step pilot 1780304. No simulation
snapshot or backup was written.

The diagnostic selected inter-oct faces by a deterministic global ID
with stride 10007. At every recorded face the wrapper checked all eight
central cells against the corresponding active-grid conserved states.
For each of 2,513 unique sampled faces, the two opposite-side records
had identical bit patterns for all 18 conserved flux components and
the limiter coefficient. The sample included 46 faces across different
MPI ranks and 7, 10 and 6 periodic wrap faces in the three directions.
The checker rejected a missing copy and a modified flux word. The source
code, effective namelist, all rank logs and output hashes are preserved
here. The `artifacts.sha256` manifest covers the recorded outputs.

The samples cover the first update on a single node only. The result
cannot prove equality at unobserved faces, across different compute
nodes, at AMR interfaces or at later times. The one-step positivity and
aggregate face checks also passed; they do not establish thermal
accuracy or a converged galaxy simulation.

Slurm accounting reported a maximum task RSS of 1,838,756 KiB for the
application step. The later replay script requests 4 GiB per CPU rather
than 16 GiB for the same single-step diagnostic. The smaller request
requires its own successful run and does not size a production zoom.
