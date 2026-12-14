# Group 434 start-epoch comparison

The [first-pass excerpt](displacement_excerpt.txt) preserves the registered
shift from music.log, the effective settings from g434/music.conf, the first
five noise reads and the three CDM displacement maxima from
g434/music.conf_log.txt, and the CAMB metadata from 200/settings.json.
The two directory names are relative to /gpfs/kjhan/RAR_QUMOND/initial_conditions
on Grammar. Job 1746560 uses [revision 95c8bfb](../../tools/lcdm_g434_enclosing_z99.sbatch).
The [earlier audit](../lcdm_g434_enclosing_audit_1596320/README.md) records
the original job's late checksum failure and separate follow-up.

| Maximum reported component in mean dx | z = 49 | z = 99 |
|---|---:|---:|
| x | 13.351467 | 6.817362 |
| y | 15.578405 | 7.954323 |
| z | 18.621846 | 9.507080 |

All three maxima fall to approximately 51% of the later-start values.
Component maxima may occur at different particles. These numbers cannot
measure the local deformation gradient, shell crossing or a gas density
floor. The first pass used the same domain shift and loaded all five noise
files after the restart checksum check. The complete four-pass noise audit
and the paired gas and mode checks are separate tests.

Both CAMB settings files report the same present-day sigma8 of 0.82526065.
Both MUSIC configurations specify 0.825072. Neither equality verifies the
absolute starting power. The [previous base-grid comparison](../lcdm_base_camb_spectra_1578580/README.md)
documents the impact of growth normalization and velocity conversion.
