# G451 continuation from redshift 29

The [original plan](../g451_pair_update_1923299/forward/children.jsonl)
assigned only eight live black hole slots to each zoom. It also limited
QUMOND to 65,536 particles per MPI rank. Either limit could stop a later
integration as the galaxy forms. The new controller increases the
capacity on the first restart from redshift 29. The two integrations
to redshift 29 keep their original executables, parameters, resources
and dependencies. The change does not create black holes or alter
the criteria for star formation, seeding, accretion or feedback.

## Which jobs to follow

At 09:22 KST on 2 January 2027 Grammar reported QUMOND 1913546 running
and ΛCDM 1923828 pending. Both must succeed before 1924292 can run.
We verified the spooled scripts, arguments, resources and dependencies
before retiring four unstarted registrations. Each old job has zero
elapsed time. The [transfer](transfer.json) supersedes those four job IDs
in the historical receipt. The original receipt remains unchanged.

| Purpose | Previous job | Current job | Requires successful completion of |
| --- | ---: | ---: | --- |
| Compare the outputs and plan the next interval | 1923829 | 1924292 | 1923828 and 1913546 |
| Measure rotation using proper radial velocities | 1923830 | 1924294 | 1924292 |
| Count stars and follow the stellar associations | 1923832 | 1924299 | 1924292 |
| Compare resolved discs with observations | 1923924 | 1924301 | 1924299 |

The [accounting](accounting.psv) and [queue](queue.psv) also show that
the QUMOND-only measurements 1924009 and 1923278 still follow 1913546.
The [submitted arguments](registrations.json) use controller revision
`2666abff7` and observer revision `d7d13fe05`. After the holds were
released, Grammar recomputed the priorities. We set Nice to 10000 on
the two single-CPU jobs to restore their original effective priority
of one. See the [resource comparison](jobs.json). The observers check
the [preceding analysis](../g451_stellar_watch_1923742/) and the verified
job mapping before accepting the new pair. Subsequent stages require the
same controller revision and the preceding observer's own child record.

## Evidence for the change

Grammar job 1923442 compared the outputs of the [first small-box
experiment](../g451_original_capacity_1923418/). All numerical datasets
and attributes agreed between the two capacities. The [first comparison](first.json)
still shows the discrepancy that failed the original strict test.
Six columns differ in 2,109 ΛCDM accretion records, each by less than
4 × 10⁻¹³ in relative terms. The [timing check](../g451_bh_clock_1923697/)
places these records after the saved state. [Job 1923872](../g451_capacity_result_1923872/)
then continued each branch from its own checkpoint. Both models gave
[exactly equal states](second.json) between capacities at the next
output. All accretion records agreed in this second interval. The cause
of the earlier difference remains open.

Job 1923478 [tested 20 synthetic continuations](staging.json) through
redshift zero with nine live sinks. It also rejected excess memory
and changed physics. The small hydro runs contained only one or two
sinks. Neither test demonstrates the evolution of nine live black holes
in a cosmological zoom. The QUMOND [merger limitation](../g451_q_sink_merge_probe_1920013/)
still applies.

## Provisional costs from redshift 29 to 24

| Model | Ranks | Black hole slots | Particle slots per rank | Estimated GiB per rank | Requested GiB per rank | Integration hours |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ΛCDM | 32 | 2,000 | 8,000,000 | 2.99 | 10 | 4.19–4.20 |
| QUMOND | 64 | 2,000 | 1,048,576 | 3.87 | 6 | 3.75–3.86 |

The [projection](cost.json) at 09:23 KST uses the previous ΛCDM interval
and QUMOND through step 930. We add 15.56 and 255.56 MiB per rank,
respectively, to 1.25 times the larger measured peak. The previous
checkpoint sizes imply 25.96 GiB for the pair. The schedule calls for
one output per model at a = 0.04, no backups and no intervening dumps.
The controller will recheck resources, physics, output schedules and
both actual checkpoints before submitting either integration to
redshift 24. These estimates exclude queue delays and further refinement.

Run `sha256sum --strict -c bundle.sha256` and `python3 -IsB verify.py`
here to check the archive. [Unit tests](unit.log) cover both observers,
the transfer and the restart logic. The [monitor tests](update-tests.log)
include both memory limits. The original registration and transition
records are in `/gpfs/kjhan/RAR_QUMOND/analysis/g451_transfer_preparation_LAXgrRKj`
and `/gpfs/kjhan/RAR_QUMOND/analysis/g451_z29_transfer_1923829`.
