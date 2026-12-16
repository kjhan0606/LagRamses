# Group 434 capacity for a finer QUMOND zoom

Grammar job 1765548 verified the HDF5 checkpoint from job 1764616 and
read its active oct counts per MPI rank. The level counts imply
72,006,460 native leaves, reproducing the run summary. The current
16-rank build has a fixed 2,500,032-oct allocation per rank and
10,286,637 owned octs across all levels at the checkpoint. The
maximum active count is 1,668,929 on MPI rank 14, which owns
10,466,472 of the 54,186,424 level-12 leaves. The matching Slurm
memory record identifies the same rank as the maximum RSS task
at 15,244,124 KiB (14.54 GiB). That accounting maximum is for one
rank, so it cannot be multiplied by 16 to infer measured node RSS.

Refining every level-12 leaf once would require 64,473,061 owned
octs and 451,311,428 leaves. This exceeds the current 40,000,512-oct
aggregate allocation even under ideal rebalancing. With current
ownership it would require 12,135,401 owned octs on rank 14 alone.
Ignoring ghost storage, that rank could refine at most 7.94 per
cent of its level-12 leaves. Summing the rank-local ceilings gives
an upper limit of 10,911,990 extra octs, or 20.14 per cent of the
level-12 leaves if the refined sites can be chosen optimally for the
existing ownership. Neighbour refinement and ghost octs consume
capacity below these ceilings. These counts are a geometry budget
and do not predict persistent ownership or the memory footprint of
a later AMR solve.

The verified 387.826 kpc physical box at z = 94.52 corresponds to
37.046 Mpc comoving. The nominal finest cell widths are:

| Redshift | Level 12 (pc) | Level 13 (pc) | Level 18 (pc) | Level 19 (pc) |
| ---: | ---: | ---: | ---: | ---: |
| 49 | 181 | 90.4 | 2.83 | 1.41 |
| 9 | 904 | 452 | 14.1 | 7.07 |
| 1 | 4522 | 2261 | 70.7 | 35.3 |
| 0 | 9044 | 4522 | 141 | 70.7 |

Thus the early 94.7 pc cells do not imply comparable present-day
resolution. A nominal 100 pc cell width at z = 0 needs level 19.
The native Morton admission limit can represent those coordinates,
but production at that level also requires tested capacity,
coarse-to-fine gravity accuracy, and a timestep that resolves gas
motion and cooling. The current solver uses synchronized timesteps
and forbids forced remapping. A later refinement test should follow
the first collapsing material and measure rank-local occupancy
before enlarging that region. Refining the full initial zoom is
already excluded by the tracked allocation at the first extra level.

[Measured counts](capacity.json) · [Slurm accounting](parent_memory.psv)
