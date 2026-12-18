# Birth and feedback scope in the calibrated L14 startup pair

The first-step Lambda CDM run 1781289 and QUMOND run 1781290 use the
calibrated L8–L14 inputs. Both effective namelists enable gas cooling,
metal enrichment, stellar formation, sink formation and AGN feedback,
and disable radiative transfer and dust. Neither the matching switches
nor a successful first step establish a matched galaxy-formation model.

The Lambda CDM effective namelist selects `rar_adaptive_birth=.true.`,
`rar_birth_level=14` and `rar_birth_cut=0.5`. The QUMOND namelist has
none of these settings. In the source, `rar_composite_birth` defaults to
false and `rar_birth_level` to zero; 1781290 enables the separate
`RAR_QUMOND_ZOOM_TRACER` switch. A tracer by itself does not enable the
composite birth selection. The star and sink formation routines therefore
do not apply the Lambda CDM L14 spatial birth restriction in 1781290. The
completed Lambda CDM first step formed no stars or sinks; the QUMOND first
step is still running. The difference must be addressed before interpreting
their later stellar and AGN populations as a controlled comparison.
Matching numerical thresholds alone will not prove the tracers have the
same physical meaning after mixing.

An existing composite-birth implementation and fixture 1776473 use a
separate target scalar with `NVAR=19`, `rar_composite_birth=.true.`,
`rar_birth_level=14` and `rar_birth_cut=0.5`. Check the calibrated inputs'
target fields and normalization before using that path. The current
QUMOND L14 job does not use this matched-birth configuration.

The QUMOND job also enables `RAR_QUMOND_FRESH_SINK=1`. The source guard
in `qumond_composite_runtime.f90` rejects a decrease in the sink count
across `create_sink` or a count above one in that mode, despite the
namelist's `nsinkmax=8`.
This is a limitation on the calculation domain, not a statement that a
real zoom region can contain only one black hole. The preloaded two-sink
fixture 1763394 verifies accretion and feedback for two existing,
non-merging objects; it does not validate multiple natural births or
mergers. Fixture 1763434 checks the first natural birth and subsequent
feedback on one and four ranks. Stellar fixture 1763091 checks gas return
from formed stars on a fixed mesh, not a converged galaxy.

For the production comparison, establish corresponding birth-selection
semantics, then exercise naturally created sink populations, mass and
energy accounting, MPI ownership, evolution and restart on a representative
adaptive mesh. Allowing multiple seeds or mergers requires a reviewed
change to the existing source transaction; do not remove its guards
without implementing and testing the associated identity and conservation
rules. Existing output, jobs, and the historical single-seed results remain
unchanged. See `g434_sink_mpi_plan_2026-12-17.md` for earlier context.
