# Prior-sample overlap of the two DR2 imaging candidates

We compared the two fitted r-band centres and ten SIMBAD aliases with the
project's 14 named lists in [overlap.csv](overlap.csv). No target name or
normalized alias matched, and no listed position lay within 120 arcsec.
The lists overlap. DR1 includes repeat detections. MHONGOOSE includes
both recorded centres. This test does not imply independence from every
published survey or erase previous use of the DR2 imaging in development.

SIMBAD explicitly lists WALLABY J125956-192430 under LEDA 44681.
The SIMBAD position differs from the optical centre by 15.35 arcsec,
compared with 12.73 arcsec for the WALLABY H I catalogue position.
The 30 arcsec 2MASS extended-source query returned no row. The SINGG
parent table lists HIPASS J1259-19 with release-1 flag N. The identifier
does not supply release-1 optical aperture measurements.

The PGC 963477 identification for WALLABY J130235-113803 rests on
positional agreement. The 2MASS extended source J13023558-1138076
lies 1.11 arcsec from the optical centre. SIMBAD lists the 2MASS alias
under LEDA 963477 but lacks the WALLABY name in the returned record.
The near-identical SIMBAD and 2MASS positions should not be counted as
two independent astrometric measurements.

The [input catalogue](../wallaby_dr2h_aliases/) gives positions, aliases,
query URLs and response identifiers. The search used Sesame by PGC name.
The attempted full SIMBAD cone query yielded no usable response. The source
lists do not inventory all alternative objects in the optical cones.
No resolved velocities, spectra or rotation curves entered either audit.
A SIMBAD search excerpt exposed a systemic velocity for the first target.
The comparisons use names and positions only. Grammar job 1804721
mistook the 2MASX header for a source. Job 1804729 parsed the numeric
designations and completed the corrected comparisons.
