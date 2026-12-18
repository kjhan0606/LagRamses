# L14 LCDM cooling replay

Grammar 1776379 completed one matched hydro step in 8 min 33 s with eight MPI ranks. The namelist differs from [1776256](../peak_pilot_l14_1775743_l_match_1776256/) only in cooling_varmax, set to 256 instead of 4. All seven RAR_COOLING_LEVEL lines agree byte for byte between logs. The initial L14 mesh contains 31,772,728 leaves when cooling runs. The subsequent refinement occurs after the thermal update.

The original cooling.json in this archive covers only the V1 level 8 bracket. For a full comparison use the seven committed energy records in run.log. The two settings give identical printed sums on each level at this early step. This does not test equality cell by cell or at later times. No output snapshots or backups were requested.

[Grammar 1776412](peak_cooling_recheck_1776412/summary.json) checks the energy sum over levels 14 through 8. [Grammar 1776440](peak_heat_volume_1776440/summary.json) checks the occupied volumes and decimal precision. Every reported level has zero change within print precision. The decimal bound covers formatting only.
