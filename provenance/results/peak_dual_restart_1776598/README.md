# Live gas and particle comparison with eight leaf corrections

Grammar job 1776598 used the clean 19-variable build 1776581 on four ranks.
The continuous branch wrote outputs at steps 4 and 8. The second branch
read step 4 and wrote step 8. The low density threshold in this small
test induces early star formation. It is unsuitable for galaxy predictions.

The file summary.json compares the two branches. The file comparison.json
compares continuous step 8 with continuous step 8 in 1776522, which used
the default smoother. Grid locations, tree flags and particle identities
match. At step 8 both runs have 65 stars and one accreting sink. The largest
component error in acceleration across levels is below 8e-10 relative to
the peak of that component on its level. The density and each of the two
passive densities differ by less than 9e-12 on that measure. This is a
small periodic box test. It does not establish zoom convergence.

The manifests for the full outputs, inputs and baseline were verified on
Grammar. The snapshots and rank logs remain there.
