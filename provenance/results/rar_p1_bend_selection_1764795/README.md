# Acceleration matching and paired-bend geometry in the Paper I pilots

Grammar job 1764795 rebuilt the published bend matrices on the original
rings. It extended the parent shape comparison to the 20 contiguous
H-alpha rings in NGC 7793, retained all 12 Carignan and Beaulieu rings
in DDO 154, and separately used the seven Iorio circular-speed rings.
The same parent rings and assumed covariance are used for all
statistics in each case.

The geometry control uses the same count of pairs and the same
original ring strides. It assigns distinct pairs outside the 0.05 dex
acceleration tolerance by minimizing the total Euclidean distance in
the natural logs of the two radial window widths and the separation
between their middle radii. Neither the force differences nor observed
velocities enter the assignment. In DDO 154 both the acceleration
matches and the excluded pairs must retain their classifications
across all eight grid and thickness combinations. The resulting
controls can occupy different physical radii. Neither their count
nor their matched geometry fixes the statistical rank.

With independent errors, the nominal NFW comparison in NGC 7793
gives shape distances of 2.31 to 2.44 on the 20 rings. Removing a
slope gives 0.175 to 0.182. Removing a quadratic gives 0.161 to 0.182.
The acceleration-matched bends give 0.080 to 0.090 and the
geometry controls give 0.041 to 0.043. Their ranks are five and six.
DDO 154 has two exact geometry matches on the 12 Carignan and
Beaulieu rings. The matched bends give 2.20 to 3.38 against
0.376 to 0.536 for the controls under the smaller formal errors.
The seven Iorio rings offer only one unmatched pair for two matched
pairs, so the equal-count comparison is unavailable. Adding this
single pair changes the nominal NFW bend distance from 0.378–0.585
to 0.407–0.647 for independent errors. For the assumed exponential
covariance the distance changes from 0.481–0.743 to 0.513–0.820.

The pointwise scalar control multiplies the same radial baryonic
acceleration by the simple QUMOND interpolation function. With
independent errors the QUMOND-versus-scalar bend distance is 0.095 for
NGC 7793 and 0.076–0.179 for the Iorio DDO 154 rings. The comparison
tests the loss of information under the statistic. Boundary conditions,
grid resolution, and averaging can also produce differences between
the scalar relation and the field calculation.

The input manifest refers to the staged copy of the pinned repository
revision. The compact archive contains the job outputs and manifests.
