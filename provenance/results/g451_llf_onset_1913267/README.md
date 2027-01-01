# G451 Lambda CDM at the first nine updates of the LLF repeat

At 02:19:57 KST on 2 January 2027, job 1913267 had reached redshift
48.578826. The [earlier HLLC run](../g451_hllc_onset_1804895/) had
already encountered negative internal energy by this expansion factor.
Both runs used the same step 772 checkpoint from job 1804836. The
[32 visible log prefixes](audit.json) of the LLF repeat contained no
warning from the check after the hydrodynamic update and synchronization.

The solver completed updates labelled 772 through 780. The 45 cooling
records covered levels 8 through 12 on each update. They accounted for
all the reported leaf cells and contained zero nonfinite cells. The
maximum fractional deviations from the parent were 2.23e-14 or less
for gas mass and 5.18e-14 or less for tagged gas mass.

The merged particle lists before AGN feedback showed 51,043,042 dark
matter particles and no stars or sinks through the start of update 780
(redshift 48.624). This census precedes the last completed gas update.
The [inventory routine](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/cuRamses/diag_eint.f90#L322-L438)
handles the merged tree at the AGN boundary. We use the gas totals
after cooling and exclude the particle counts at that stage because
the lists can have repeated entries.

The rank logs may buffer messages. The two runs also differ in slope
limiter, executable and MPI decomposition. A comparison of the visible
prefixes cannot isolate the effect of the flux or certify the final
snapshot. The production checks still require the full logs and the
output at redshift 39.

The [last four updates](status_021953.json) averaged 77.68 seconds.
At this rate the remaining 239 updates would reach redshift 39 around
07:29 KST. Output and verification add time. The [queue](queue_021953.psv)
shows job 1914530 waiting for 1913267. The paired analysis uses the
[verified QUMOND checkpoint](../g451_z39_validation_1910324/).
QUMOND job 1913546 has a separate target at redshift 29.

## Reproduction

The [audit](audit.py) reads the recorded byte counts and verifies each
prefix digest. It checks the executable and input hashes and resolves
the shared restart path. It does not read the full HDF5 data.
The tests also check that a warning outside rank zero, a missing rank,
a missing merged inventory and altered cooling counters cause rejection.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB verify.py -v
```

## First refinement above level 12

The mesh reached level 13 at the start of update 840. Its 27 new
octs supplied 216 leaf cells on that level. The original audit expected
five cooling records at every update and failed when the sixth appeared.
The revised audit reads the mesh before each update. Each oct supplies
eight cells, and each child oct removes one of them from the count of
leaves. We check the cooling count separately on every level and the
total against the inventory after cooling. The solver and the original
nine-update record are unchanged.

The [extended log sample](refinement_step847.json) ends after update
847 at redshift 45.677. There were 68 updates with five cooling records
and eight with six. All 388 records agreed with the mesh and reported
zero nonfinite cells. The merged lists showed no stars or sinks through
the start of update 847. The maximum relative changes from the restart
were 2.23e-14 or less in total gas mass and 5.19e-14 or less in tagged gas
mass. These counts refer to the entire box. The first refinement alone
cannot identify a centre of rotation. The test command above replays
both samples.

The [comparison with QUMOND](../g451_llf_refinement_1913267/) uses
a separate sample through the same completed update. It also checks
the proper time interval and the heating and cooling terms.
