# Overlap of the seven WALLABY DR1 candidates with five previously examined samples

We queried SIMBAD via CDS Sesame using the seven PGC identifiers in the [group catalogue crossmatch](../wallaby_dr1_paper2_identity/). Each returned SIMBAD object identifier agrees with a source in the archived 30 arcsec cone about the corresponding optical centre. The [alias file](../wallaby_dr1_aliases/aliases.csv) contains 141 names for the seven counterparts, the exact query URLs, and response checksums. Six objects explicitly list the matching WALLABY identifier. The seventh, IC 3576, also has the names DDO 138, UGC 7781, and LEDA 42074. Its optical centre is 1.91 arcsec from the SIMBAD position.

Grammar job 1804390 checked the candidate names and positions against the project versions of five catalogues. The position test uses the 120 arcsec radius of the original selection. The name test compares normalized strings, including PGC/LEDA equivalents. We also checked the main catalogue names of alternative sources in the same 30 arcsec cones. The table counts candidate fields. The last column gives the smallest separation across all seven candidates for each comparison catalogue.

| Catalogue | Entries | Candidate alias matches | Fields within 120 arcsec | Closest separation, arcmin |
| --- | ---: | ---: | ---: | ---: |
| SPARC | 175 | 0 | 0 | 52.68 |
| LITTLE THINGS | 41 | 0 | 0 | 559.82 |
| PHANGS annuli | 80 | 0 | 0 | 100.58 |
| WALLABY DR2 high resolution | 80 | 0 | 0 | 213.94 |
| VERTICO geometry | 37 | 0 | 0 | 35.61 |

The identity check applies to the listed catalogues and does not certify independence from every earlier observation or from method development on the DR1 images. Multiple catalogue detections remain in the UGC 7913 and NGC 4668 fields. Aliases identify optical counterparts but do not deblend H I emission in a telescope beam. The service can return other metadata, including a systemic velocity seen during the UGC 7913 service probe. The archived extraction uses identity fields only. The audit used no resolved velocities, spectra, velocity fields, or rotation curves and makes no kinematic model comparison.

[All 35 comparisons](overlap.csv) · [Seven query records](../wallaby_dr1_aliases/aliases.csv)
