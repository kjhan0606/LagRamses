# Group 451 at a common redshift of 39

Grammar 1804886 used revision 0f94734c to check both output schedules.
It read the two 100 cMpc/h control snapshots at z = 84.471 with the
fixed-epoch reader. Both [QUMOND](q.json) and [ΛCDM](l.json) summaries
matched the earlier measurements byte for byte. A separate two-rank
restart on a smooth periodic gas field (1804858) reproduced the same
volume-weighted rms gravitational field at a = 0.020003 in 2,808 leaf
cells. The new comparison checks the clock, source generation, leaf
count, residuals and rms field at the output boundary. An integration
that stops exactly at the requested expansion factor has no subsequent
gas update to replay. These checks apply to this small restart. They
do not establish field convergence in the galaxy zooms.

The two example namelists use illustrative starting metadata. Only
the parent outputs determine the real start times, step counts, and
storage estimates at runtime. The schedule check rejected mismatched
starting epochs and compared all physics settings with the preceding
decks. See [the control results](result.json). At the timestep cap,
the adopted QUMOND background requires about 779 coarse updates from
z = 99 to z = 39. Adaptive steps can increase this number.

## Hydrodynamic continuation

Both jobs wait for the successful completion of 1804835 and 1804836.
The QUMOND and ΛCDM solvers then advance independently to a = 0.025.
Each reads output 00004 and writes one new output 00005. The effective
inputs will be stored in the run directories below.

* QUMOND 1804893 uses 16 ranks and 320 GiB. Its input is
  `/gpfs/kjhan/RAR_QUMOND/runs/g451_z39_q_1804893/effective.nml`.
* ΛCDM 1804895 uses 8 ranks and 256 GiB. Its input is
  `/gpfs/kjhan/RAR_QUMOND/runs/g451_z39_l_1804895/effective.nml`.

Both use noutput = 1, match_aout = true, tout = 1e100 and
foutput = fbackup = 1e9. Each job has 46 hours and a limit of
512 updates. The runner requires an actual checkpoint at the target.
The estimated new storage is 10.1 + 16.0 GiB, with 62.46 TB free at
submission. The runtime check uses the actual parent size and requires
space for twice that size plus 4 GiB in each branch.

Grammar 1804899 compares the two pairs of checkpoints after both
integrations finish. It uses the physical units and elapsed proper time
of each model separately. Whole-box and tracer masses measure early
evolution. A spatially resolved galaxy catalogue is still required for
the rotation curves and the RAR.

The complete run manifest is in grammar_artifacts.sha256. It refers
to the original paths under
`/gpfs/kjhan/RAR_QUMOND/analysis/zoom_extend_control_1804886`.

Both Group 451 decks specify interpol_type = 0 for mesh refinement.
The separate [dense-gas test](../zoom_dense_remap_1804885/README.md)
showed why this matters. With default interpolation four new cells
acquired negative internal energies. With the production rule the
dense calculation advanced through the refinement and restart.
The last field before saving and the first after restoration in
job 1804892 both have 1,205 leaves and rms acceleration
3.474869546705583e-4 in code units.
