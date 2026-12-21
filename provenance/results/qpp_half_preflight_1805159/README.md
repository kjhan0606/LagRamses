# A shorter time step for the LCDM control at z = 71.08

The [original restart](../zoom_lcdm_transport_1805142/) already reported
negative internal energy densities before cooling. Its scheduled output
must fail the thermal check even if the file is readable. We kept that
job and its existing dependencies intact.

Grammar 1805159 completed the restart checks with revision 30ae45ac.
The reader recovered the previous summary, physical units and stellar
source record of 1793479 exactly. It read 49,970,817 particles in
output 00002 at step 175. It also checked that the new analysis refuses
a negative gas diagnostic on a synthetic log. This was a read-only
check of the prior snapshot. The new trajectory is pending.

The full [effective input](submission/effective.nml) for job 1805170
differs from job 1793735 in two lines. We halved aexp_step_limit from
0.0009 to 0.00045 and raised nstepmax from 440 to 620 so that the
integration can reach the original output time. The HLLC solver, slope
limiter, pressure option, cooling, feedback, initial data and executable
are unchanged. The output audit checks the actual fractional increases
in scale factor and rejects any godunov+sync alert across all ranks.
The shorter step tests sensitivity to temporal discretization. It may
still fail in the presence of spatial reconstruction errors.

| Grammar job | Work | Starts after |
| --- | --- | --- |
| 1805170 | LCDM integration, 8 CPU ranks, 256 GiB, 46 h | 1793735 exits |
| 1805171 | Compare acceleration and velocity at matched epochs | 1793734 and 1805170 both succeed |
| 1805172 | Count dense gas cells and stellar particles | 1793734 and 1805170 both succeed |
| 1805173 | Measure gas growth in the original apertures | 1805171 succeeds |

All four submitted scripts matched the copies at revision 30ae45ac.
The new jobs use distinct output directories. The submission audit of
/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_p3_z71_l_1805170/effective.nml
gave noutput = 1, aout = 0.01387312356273937, match_aout = true,
tout = 1e100 and foutput = fbackup = 1e9. One checkpoint of 16–22 GiB
is expected, with 40 GiB allowed for the run and 62.43 TB available.
The analyses request no new dumps. The preflight manifest refers to
/gpfs/kjhan/RAR_QUMOND/analysis/qpp_half_preflight_1805159.

Both models here use the 100 comoving Mpc/h control volume. No change
was made to the 25 comoving Mpc/h galaxy zooms. An accepted output would
establish neither convergence nor a resolved rotation curve.
