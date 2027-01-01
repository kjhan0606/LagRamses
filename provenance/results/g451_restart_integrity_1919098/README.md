# G451 restart integrity at high refinement

A correct G451 output can fail a floating-point test of total volume
when the gas first occupies level 20. We reproduced the failure in a
[small HDF5 box](../../tools/test_zoom_epoch_volume.py). Its final three
levels contribute 5, 23 and 8 leaves. The sum rounded to one minus
2⁻⁵³. A second test removed a single level-20 leaf from a different
mesh, yet its computed volume still rounded to one.

We now [count volume](../../tools/zoom_epoch.py) in units of one
finest cell. The volume of a complete level-20 box equals 2⁶⁰ units.
Each refined cell must contribute one oct to the next level. We also
check the refinement flags and the lengths of the gas arrays. These
checks validate the counts and volume. They do not test each oct's
spatial position. The stored units, gas mass sums and model settings
are unchanged.

Long integrations can need many intermediate outputs. The [restart script](../../tools/g451_l13_restart.sbatch)
now points the initial conditions and stellar tables directly at the
directories used by the parent. It checks their identity and records
the resolved paths in each new run. The [test](../../tools/test_g451_restart_inputs.py)
traverses 64 consecutive restarts. All [52 checks](tests.log) passed.
We inspected the [headers and shapes](headers.txt) of four native
files. Grammar [1919112](volume-scheduler.txt) will compare all of the
saved summary values for ΛCDM 1804836 and QUMOND 1804835 at z = 48.98.
It reads the two level-12 snapshots and writes no new dumps. This
replay tests compatibility with existing files. The level-20 check
uses synthetic data.

## Submission on 1 January 2027

We left the four first-epoch writers and their comparison 1915730
in place. The [nine new controls](replacement.psv) use [the tested revision](revision.txt).
We matched their [spooled scripts](scripts.psv) to the committed
files, carried over resources and dependencies, then retired the
[previous controls](retired.psv) before they ran. The [queue](active.psv)
confirms that 1919098 waits on 1915476 and 1915477. The two integrations
were still pending. The [migration](migrate.py) is a record of this
one transition in the registration directory and requires its original
inputs. It is not a general submission command.

## Time available for the first common output

The [first-step pilots and earlier L12 intervals](../g451_l13_first_pair_1915476_1915477/)
give the estimates below. We use the entire pilot allocation for
startup and the first step and set aside a provisional 900 s for I/O
and verification. For a limit T in seconds and N estimated updates,
the available mean time per subsequent update is (T − pilot − 900)/(N − 1).

| Model | Pilot elapsed | Estimated updates | Expected runtime | Allocation | Available mean after first update |
| --- | ---: | ---: | ---: | ---: | ---: |
| ΛCDM | 1,466 s | 175 | 18.14 h | 28 h | 565.7 s |
| QUMOND | 1,601 s | 160 | 23.41 h | 36 h | 799.4 s |

The requested output fixes the expansion factor. The number of steps
can change. For 161 QUMOND steps the corresponding mean is 794.4 s.
The [live timing task](../g451_l13_live_watch_1916034_1916036/) uses
the latest four and twelve intervals. At submission the scheduler
reported no start time. The estimates exclude queue delays.
