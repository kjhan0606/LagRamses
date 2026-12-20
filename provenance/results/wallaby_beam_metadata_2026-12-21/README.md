# H I imaging metadata for the two fields most sensitive to changes in line profiles

We looked for a second spatial measurement of WALLABY J124350−003344
and J124531−003203 on 21 December 2026 KST. Only public metadata
and registered integrated intensity images entered the work. No
target velocity map, line profile or data cube was read.

The [WALLABY DR1 archive](https://wallaby-survey.org/data/data-pilot-survey-dr1/)
places both fields in the NGC 4636 release. For each object we checked
the source image itself. Use the FITS BMAJ and BMIN for beam matching.
The values around 25 arcsec under s_resolution in CADC describe the
archive entries and disagree with the 30 arcsec major axes in the
integrated intensity headers. They cannot be counted as evidence
of a second resolution.

[WALLABY DR2](https://wallaby-survey.org/data/data-pilot-survey-dr2/)
lists 80 high resolution detections. The positional test used all 80,
including objects outside the Paper II image sample. The identifiers
are based on the [SIMBAD position of NGC 4653](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=NGC4653)
and [SIMBAD position of NGC 4668](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=NGC4668).
Do not treat the group identifier PGC 42975 in the earlier survey
tables as the optical counterpart of J124531. It identifies NGC 4666.

The [query log](queries.csv) records the full selection and row counts.
The [retrieval script](../../tools/rar_p2_archmeta.py) writes to a new
directory. The four response tables are catalogue rows. They contain
file identifiers but no data taken from the listed cubes.

* The [CASDA TAP service](https://casda.csiro.au/casda_vo_tools/tap/examples)
  search required the image footprint to include the H I centroid,
  more than one channel, and overlap with 0.211–0.214 m. The wavelength
  interval includes the two redshifted H I lines. We inspected the
  [34 entries](J124350_casda.csv) and [37 entries](J124531_casda.csv).
  The NGC 4636 mosaic and restored spectral cubes have about 30 arcsec
  resolution. Null or zero resolution, visibility data, weights and
  residuals do not qualify as higher resolution images.
* The [CADC TAP service](https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/)
  search required a WALLABY source plane intersecting a circle of radius
  0.04 deg. In the [J124350 field](J124350_cadc.csv) we found its
  own source plane. The [J124531 field](J124531_cadc.csv) also intersects
  J124508−002747. An overlapping product footprint alone does not
  establish contamination by another galaxy.
* Both [NRAO TAP](https://science.nrao.edu/facilities/vla/archive/scripted-access-to-the-nrao-archive)
  requests failed at the archive database connection. Neither request
  returned a usable list of observations. This is not a null detection.

[Walter, Dahlem & Lisenfeld (2004), section 2.1](https://doi.org/10.1086/382774)
give a direct lead for NGC 4668. Their VLA H I observations of the
NGC 4666 group used D configuration on 1996 August 13 and C configuration
on 1997 June 24–26. The natural beam was 29.6 × 22.2 arcsec. Their
ROBUST 0.25 image used an 18.7 × 16.2 arcsec beam. The latter is a cube
specification. We have not established the availability of a standalone
moment-zero FITS image with that beam or usable coverage across the
three annuli of NGC 4668. Check those properties and the primary-beam
correction before using any retrieved image. The interaction described
by the authors is an additional reason to test deviations from circular
motion separately from beam weighting.
