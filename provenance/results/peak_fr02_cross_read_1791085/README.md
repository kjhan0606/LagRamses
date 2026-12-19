# NGC 2403 across a refinement boundary at three spacings

Grammar 1791085 added 31.25 pc runs [1791062](../peak_fr02_cross_1791062/)
and [1791063](../peak_fr02_cross_1791063/) to the
[125 and 62.5 pc test](../peak_fr02_cross_read_1791078/). The finest
runs used 1,079,688 leaves with 819,200 on the finest level. Both solves
in both runs met the 1e−9 tolerance. The input weights, geometry and
field checks in the linked note also apply here. The original coarse
rows reproduce exactly.

At stellar mass-to-light ratios 0.5 and 0.7, moving the boundary changes
the 64-angle median estimator of the three-point model difference
by 0.83% and 2.00%, respectively, at 31.25 pc. The corresponding changes
for the 2048-angle medians are 1.15% and 2.30% of the original 64-angle
value. Thus angular sampling alone affects the reported sensitivity.
See [1791120](../peak_fr02_projection_1791120/) for the projected
circular-speed estimates and figure.
