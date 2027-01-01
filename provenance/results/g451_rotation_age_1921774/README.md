# Gas motion in G451 at equal redshift and at similar elapsed times

Grammar [job 1921774](binding.txt) waits for [the velocity analysis](../../tools/g451_rotation_extent.py)
in job 1921517. This is a registration record. The paired L12 result at
redshift 39 is pending. The L13 production jobs 1915476 and 1915477 run
independently of this analysis.

## Why compare two times?

The ΛCDM and baryon-only QUMOND backgrounds assign different elapsed
times to a given redshift. At z = 48.98 the [two outputs](../g451_pair_update_1890162/report.json)
correspond to about 31.55 and 79.75 Myr since z = 99. A comparison at
fixed redshift therefore mixes changes in the gas dynamics with differences
in how long each system has evolved. The planned ΛCDM output at z = 39
falls near 50.91 Myr. The [earlier QUMOND output](../g451_pair_update_1899844/report.json)
at z = 58.83 falls near 50.59 Myr. The offset is about 0.33 Myr, or 0.64%
of the ΛCDM interval. This match refers to time since initialization.
The two outputs have different scale factors and background densities.

The [analysis](../../tools/g451_rotation_age.py) compares ΛCDM at z = 39
with QUMOND at z = 58.83, 48.98 and 39. The first two samples bracket
the elapsed time. The third shares the redshift. Each time is recomputed
from the corresponding header by integrating da/(aH) from a = 0.01.
The output lists the signed time offsets and the closest fractional offset.
It gives ΛCDM minus QUMOND for each comparison. A consistent sign across
the samples establishes neither monotonic evolution between them nor a
causal effect of the gravity law. The hydro solver also changes after
z = 48.98. No centre or velocity is interpolated.

## What the measurements mean

* The same comoving cells define the 2,015-cell parent selection and three
  spheres around base cell (126, 126, 127). The radii span 2, 4 and 8 base
  cell spacings. For the gas in each region the instantaneous logarithmic
  growth rate of its rms proper radius is reported in km/s/kpc and in units
  of H. A normalized value between zero and one indicates expansion slower
  than the background. A negative value indicates contraction. Fixed cells
  can exchange gas. They do not track a conserved parcel. If stellar births
  or sinks suppress the upstream measurement, the joint comparison of
  fixed regions is left empty.
* At each tagged density maximum the local gas angular momentum defines
  the axis. The model comparison uses the absolute mean azimuthal speed,
  mean proper radial speed divided by HR and the ratio of the azimuthal
  speed to the larger of the proper radial rms and azimuthal dispersion.
  Each table uses its own H to restore the radial Hubble flow before the
  first and second radial moments are compared. Only resolved radii present
  in all four profiles enter the differences. Each pair of profiles also
  has its own list of adjacent radii where streaming dominates and the
  direction stays consistent within each model. An unresolved sample
  breaks an interval. The spin axes may differ between models.
* Star and sink counts cover the box. A local streaming interval alone
  cannot establish a stellar disc, a circular speed or a radial acceleration
  relation. The stellar-centre and resolution checks remain separate.

## Reproducibility

[Preflight](preflight.txt) checked historical header digests, epochs,
expansion rates, cell counts and radii in both models. All [17 tests](tests.txt)
passed on Grammar. The test-only scheduler ID differs from the submitted
job. The [batch script](../../tools/g451_rotation_age.sbatch) pins the
[upstream jobs](upstream.psv), the [historical summaries](parents.sha256)
and the [source revision](revision.txt). It accepts only the replacement
ΛCDM run 1913267 paired with QUMOND 1910324 in report 1914530. It must
reproduce the z = 39 velocity report from 1921517 before writing the result.

The job requests one CPU and 1 GiB for three minutes. It reads summary
tables and text headers and writes no new snapshots or backups. A verified
result requires G451_ROTATION_AGE_VERIFIED in COMPLETE, no FAILED marker
and valid output and parent checksums in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_rotation_age_1921774/`. The new
report there will be named `comparison.json`.
