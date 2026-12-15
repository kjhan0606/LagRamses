# L8 failure follows the dense shell when two mesh boundaries move

Grammar 1756273 (bed953e) read the unsuccessful wide run 1756258
and the baseline 1756061. Both completed seven updates and rejected
the eighth. The analysis matches all 8000 common L8 cell centres and
initial densities, then compares the incoming phase-zero states.

Moving the x and y boundaries out by two fine cells left all 43
nonpositive cells at the same physical coordinates. No additional
cells failed. The minimum internal energy density went from
-1.50553e-6 to -1.51697e-6 in code units. Of the 43 cells, 22 touch
the dense x or y faces without touching a dense z face and 21 also
touch a dense z face. None touch only a dense z face. The original
dense cube occupies fine indices [128,144) on each axis.

This weakens an explanation tied specifically to the distance of the
x and y refinement faces. The test preserves the z faces, the initial
density step and the imposed velocity structure. It cannot exclude all
boundary effects or identify a single flux term. Both trajectories
remain rejected. See the [design](../qumond_eightwide_1756258/launch.md)
and [energy localization](../qumond_kickenergy_1756188/README.md).

[Matched sites](pairs.csv) · [Layer counts](layers.csv)
