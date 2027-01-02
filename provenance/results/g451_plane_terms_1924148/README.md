# G451 radial accelerations at fixed position and plane

The [native comparison](../g451_plane_scan_1924027/measured/) found opposite
directions at the ΛCDM peak in every sampled plane. Both the density and
gravity law changed between zooms. The [earlier fixed density test](../g451_field_terms_1923860/)
used one plane at each peak. [Job 1924148](submission.txt) now asks how
often the direction changes under each intervention over the same
orientations as the native comparison.

The [calculation](../../tools/g451_plane_terms.py) uses the four original
snapshots at redshifts 48.98 and 39. Each epoch uses the two gas peaks
including the buffer. We deposit the sources independently on periodic
256³ and 512³ meshes. We solve Newtonian gravity for the full ΛCDM source.
For each gas distribution separately we solve Newtonian gravity and
QUMOND without CDM, for five fields in total. Each field uses the same
centre and plane in each comparison. The statistic is the median of the
inward component of the peculiar acceleration relative to the centre.
The background acceleration is excluded. We require the earlier 64-ray
medians for both gas spins on both meshes to agree within 1e-9 in
relative terms plus 1e-25 m/s² in absolute terms.

## Reading the table

Each fraction uses the entire hemisphere of plane normals with
Gauss–Legendre weights in the polar cosine and equally spaced longitudes.
The first two normals correspond to the gas spins and have zero weight.
The two quadrature orders have 144 and 576 normals. We measure all three
radii of 8, 12 and 16 proper kpc. Each radius exceeds twice the cell width
on both meshes. Each field uses 128 azimuths and two subsets of 64.

The first six fractions give opposite signs on the 512³ mesh using 128
azimuths. The comparisons are the full models, CDM removal, a change in
law at each gas distribution, and a change in gas distribution under
each law. For `stable_by_source`, all five signs must persist across both
meshes and both subsets of azimuths. The two laws must agree for each
gas distribution. Changing the gas distribution must reverse the sign
and removing CDM must preserve the ΛCDM sign. The last two columns give
agreement of the two full models with the stored AMR signs at 128
azimuths, and the intersection of agreement with the preceding criterion.
ΛCDM stores the acceleration before the next Poisson solve. The diagnostic
is instantaneous and cannot establish the cause of past gas evolution,
orbital support, or the abundance of galaxies.

The [job](job.sbatch) uses four CPUs with 56 GiB for at most 35 minutes,
with no new dumps or backups. It writes to
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_plane_terms_1924148`. The
[preflight](preflight.json), [tests](tests.txt) and [queue](queue.json)
record submission only. Run `python -sB test_verify.py` for the synthetic
comparison and `python -sB verify.py OUTPUT_DIR` to verify the two output
tables against the stored arrays. The [verification](verify.py) uses
the extrema across both meshes and all three azimuth samples.
