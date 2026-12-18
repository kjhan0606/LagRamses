# Footprint coverage of two WALLABY candidate positions

Grammar job 1778978 completed in three seconds with exit code 0. It
compared the two already acquired WALLABY moment-zero maps and
SkyMapper r-band cutouts for J130311-172230 and J130323-172339. The
analysis used each source's finite positive native intensity pixels and
mapped their WCS coordinates to the nearest pixel in the other cutout;
it also checked the largest connected positive component. No spectra,
velocity maps, rotation curves or simulation snapshots were accessed.

For each direction, none of the selected positive source pixels fell
inside the other source's moment-zero cutout. This is **zero coverage of
the source pixels**, not an observed zero overlap. The overlap fraction
among covered source pixels is therefore undefined (`null`). These
source-specific cutouts cannot settle H I blending or independence;
missing emission outside either cutout remains unknown. Nor does this
screen assess the nearby DDO 161 or J130314-172514. The prior
[source-separation hold](../rar_p2_dr2h_overlap_1773240/) remains.
A broader image or a justified source-separation analysis is needed.

Job 1778973 was the first execution. Its output expressed zero overlaps
relative to all source pixels without distinguishing their missing
coverage. That numerical description could be misread as an empirical
non-overlap, so 1778978 supersedes it and records undefined conditional
fractions. `initial_overlap_1778973_superseded.json` is preserved for
transparency. Neither result should be used as evidence for independence.
The r-band diagnostic image with selected H I contours is at
`/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_candidate_footprint_1778978/candidate_footprints.pdf`;
it is an exploratory display, not a calibrated surface-brightness fit.

`artifacts.sha256` describes all original outputs, including the figure
files that are not copied here. `archived.sha256` covers this compact
record. The prior [image-acquisition audit](../rar_p2_skymapper_images_1778922/)
records image calibration and shared-exposure limitations.
