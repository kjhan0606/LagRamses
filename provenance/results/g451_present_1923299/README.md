# Conditional evolution of the original G451 pair to the present

[Job 1923299](jobs.jsonl) waits for the original ΛCDM integration
1913267 to finish at redshift 39. The same QUMOND output from 1910324
and the separate QUMOND continuation 1913546 are still bound to the
comparison. The [queue sample](live.psv) on 2 January 2027 at 04:40 KST
shows all four integrations running, including jobs 1914121 and 1914122
for the separate resolution study. No integration beyond redshift 4
has been submitted.

The [previous registration](../g451_epoch_chain_1923171/) would stop
at redshift 4 even if the gas in one galaxy had yet to settle into
rotation. At that epoch the [collisionless parent](../g451_parent_mass_budget_1914351/)
contains the mass equivalent of about 1.69 million fine CDM particles
in the progenitor. This estimate motivates checking for a resolved
galaxy at that time. The hydro models may reach that stage at different
epochs. The original L12 fields differ from the fields in the
[matched resolution comparison](../g451_l12_start_1914121/), so the
two data sets should be analysed separately.

## Decision at each output

The [controller](../../tools/g451_forward.py) reviews redshifts
19, 14, 9, 7, 4, 3, 2, 1 and 0. It pauses for comparison when the
two stellar frames have a common interval of adjacent resolved
samples with consistent rotation in each galaxy, the lower bound
on the finest CDM count in the ΛCDM halo reaches one million, and
neither axis depends on a single star. This decision identifies a
candidate for comparison. An observed RAR or convergence of the two
rotation curves requires additional evidence.

When those criteria are unmet, the [next restart](../../tools/g451_rank_epoch.py)
uses the same 32 ΛCDM and 64 QUMOND MPI ranks and the same native
domains. The caller checks both checkpoint histories, current storage,
per-rank memory and the last four and twelve full updates before any
submission. Each approved leg schedules one new output per model
and zero backups. Later legs allow at most 1,024 updates, subject to
the existing 46-hour limit. If the measured requirements exceed a
limit, automatic evolution stops for review.

| From redshift | To redshift | Target expansion factor | Standard write number |
|---:|---:|---:|---:|
| 4 | 3 | 0.25 | 13 |
| 3 | 2 | 1/3 | 14 |
| 2 | 1 | 0.5 | 15 |
| 1 | 0 | 1 | 16 |

A QUMOND history that includes the earlier split near redshift 34
uses one higher output number. The time integral allows the same
roundoff at the present epoch as the native checkpoint validation.
At redshift zero the controller records either the candidate or a
reason for stopping. Missing RAR data, missing resolution data,
insufficient particle counts, an unreliable stellar axis and absence
of a common rotation interval have distinct outcomes. No job follows
the final review.

At redshift 4 and later a 2 kpc aperture around a gas peak can sample
fewer than three leaves. In that case, or for zero angular momentum,
the gas measurement records the unresolved frame and returns no
ring speeds. If no leaf is present, the spherical flow analysis also
records the missing local velocity. Other centres and the independent
stellar analysis remain available. Nonfinite angular momentum still
fails the measurement.

## Validation and registration

The [regression tests](tests.txt) exercise the real argument parsers,
missing gas, terminal decisions, a corrupted pair and simulated Slurm
calls. The [restart exercise](ranks.json) produced 20 test decks across
both models with synthetic particle records. It checked stellar identity,
the birth and feedback records, and input changes through the final
output. These tests did not launch a hydro solver.

| Purpose | Previous job | Current job | Requires success of |
|---|---:|---:|---:|
| Pair and continuation at redshift 39 | 1923171 | 1923299 | 1913267 |
| Gas motion at similar elapsed times | 1923173 | 1923301 | 1923299 |
| Register the redshift 29 rotation measurement | 1923175 | 1923303 | 1923299 |
| Gas circulation | 1923177 | 1923305 | 1923299 |
| Velocity shear | 1923179 | 1923307 | 1923299 |
| Shear figure | 1923181 | 1923309 | 1923307 |

We verified the pinned revision, scripts, job resources and parent
IDs before releasing the held replacements. The [accounting record](accounting.psv)
shows zero runtime for each retired job. The [registration script hashes](registration.sha256)
refer to the Grammar submission directory
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_present_registration_e7331a832`.
The [production status](status.json) reports no stars or sinks at the
last sampled mesh in either original integration. The late outputs
and their actual resource requirements remain unknown.
