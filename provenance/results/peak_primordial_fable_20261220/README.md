# Review of a restricted MPI experiment

Fable (claude-fable-5-2, read-only, tools disabled) reviewed the
plan and supplied extracts. The full prompt and response are stored
alongside their checksums. The reviewer supported a four-rank run
and one synchronized restart. Conditions for extending the result
include exact source progress by particle ID, identity rejection and
direct evidence of a positive transfer across rank ownership.

The experimental build adds an explicit suffix to the source record.
Its additional path requires mode 127, the adaptive composite
baryonic mesh, cloud metadata on restart and an intact synchronized
checkpoint. It leaves native and ordinary serial restart restrictions
in place. The test counts remote receivers separately, since the
particle partition normally places stars on the rank that owns the
receiving leaf. No remote transfer is inferred from MPI use alone.
