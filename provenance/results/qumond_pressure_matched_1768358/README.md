# Matched compiler comparison for QUMOND pressure rescue

Grammar build 1768351 recompiled the same four unmodified donor translation units with the same Intel `-fp-model precise` option used for modified build 1768096. Job 1768358 restarted both binaries from the same z~49 QUMOND checkpoint for three coarse steps on 16 ranks, with pressure rescue disabled and no new simulation outputs.

All three printed `RAR_QUMOND_EVOLVE_END_V1` rows and all seven `RAR_QUMOND_PUBLICATION_V1` rows were identical as parsed floating-point values at the precision printed in the logs. The earlier comparison against the original donor binary differed slightly in those same records. Matching the compiler settings is consistent with the earlier difference arising from compilation settings, although this aggregate comparison does not prove a unique cause or establish bitwise identity of the complete gas fields.

The enabled-rescue case in job 1768186 had zero correction events, so neither job verifies that negative internal energy is corrected correctly. The implementation remains diagnostic only, with output prohibited and source tripwires active. The raw per-rank logs are retained in `/gpfs/kjhan/RAR_QUMOND/runs/qumond_pressure_rescue_gate_1768358/` and the captured scheduler job recorded no new snapshot or backup.
