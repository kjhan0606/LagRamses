# G451 gravity at fixed centre and fixed ring orientation

The [earlier comparison](../g451_field_terms_1923860/) uses each model's
gas density peak and local angular momentum together. The peaks are
43.32 proper kpc apart at redshift 48.982 and 46.15 proper kpc apart at
redshift 39. A difference between the two frames could arise from moving
the centre, rotating the plane, or both.

Grammar job 1923916 uses the [native acceleration](../../tools/g451_plane_scan.py)
at both peaks in each field. The original ΛCDM and QUMOND zooms differ
in their matter distributions as well as their gravity laws. The
comparison tests the dependence on geometry before stars form.
The calculation cannot measure a galaxy rotation curve or isolate
a change in the field equation.

## Reading the output

At each centre we subtract the central acceleration and project onto
the inward radius. For each plane, the scalar is the median over 128
azimuths. Two interleaved samples of 64 measure sensitivity to angular
sampling. The first subset must reproduce the earlier native values
at 8, 12 and 16 proper kpc for each model's own peak and spin.

The two spin directions have zero weight in the angular integral.
The remaining 144 and 576 normals form two independent quadrature
rules on the upper hemisphere. Opposite normals specify the same plane.
Each rule integrates to one. Fractions measure solid angle, with no
assumption about the distribution of real galaxy orientations.

In `planes.json`, the first and second signs always refer to ΛCDM
and QUMOND, in that order. For `fields_at_peak_*` we change the field
and keep the peak fixed. For `peaks_in_field_*` we move the centre
and keep the field fixed. Positive means inward peculiar acceleration.
Each fraction uses the whole hemisphere as its denominator. A ring
must span at least two maximum leaf widths in radius and miss the
central cell in both measurements. Unresolved planes count separately.
A sign change between the 128-ray result and either 64-ray subset
contributes to `offset_sensitive`. The stable fractions omit these
planes without rescaling. The two quadrature orders assess the
sensitivity of the fractions to the number of planes.

The arrays in each `samples.npz` index field, peak, radius, normal and
azimuth rule (128, even 64, odd 64). The first two normals follow the
two gas spins. Each pair of models uses the order ΛCDM, QUMOND.
The [script](job.sbatch) and [source revision](revision.txt) identify
the inputs. The output directory on Grammar is
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_plane_scan_1923916`.

At 08:13 KST on 2 January 2027 the [job](status.json) was pending for
priority. The [four tests](tests.txt) cover synthetic fields and masks.
No physical measurements are available in this registration record.
