# Fixed two-cell cloud rejected on the L8 hierarchy

Grammar 1756394 (65e6a144) used the same effective namelist as
[1756322](../qumond_eightroom_1756322/launch.md) in
/gpfs/kjhan/RAR_QUMOND/runs/qumond_l8_narrow_from_1756322/l8/seed/effective.nml.
It retained the original 16 synchronized updates of 0.025 and zero
scheduled snapshots and backups. Both native stellar and sink cloud
widths were reduced from 0.125 to 0.0078125 box lengths. At z=49
these are cube sides of 40 and 2.5 proper kpc respectively. The
initial dense cube is 20 proper kpc across.

The first gas update ended and 7697 stars were registered. No
physical sink existed. Publication then stopped because a cloud
overlapped a leaf wider than its side. In d8827b5 the visit routine
in patch/lagRamses/qumond_composite_clouds.f90 enforces this
condition at every recipient, including periodic images. A width
resolved at the finest level alone is insufficient. The rejection
is retained. No evolved narrow-cloud force or seed outcome is claimed.
A uniform frozen-source experiment can test force sensitivity at
matched positions, but cannot validate native time evolution.
