# MHONGOOSE DR3 independent-galaxy imaging screen

Grammar job 1765669 completed at `abc6ccc5`. The analysis
verified the [33 registered FITS files](../mhongoose_dr3_screen_inputs/README.md)
from the [public deep release](https://mhongoose.astron.nl/Public-Data-Release.html)
and reads no velocity maps or cubes. All 77 galaxy-window
combinations remain in the results. Seventeen satisfy the
image footprint and two-beam condition. Ten also pass the
positional independence and optical counterpart checks.

| Imaging candidate | Surviving middle radii (arcsec) | Common opposing pairs | Worst ray beam (arcsec) |
| --- | --- | ---: | ---: |
| IC 1954 | 72, 88, 104 | 11 | 15.788 |
| NGC 1672 | 72, 88, 104, 120, 136, 152, 168 | 11 | 14.682 |

The seven other coverage passes belong to NGC 289. This object
matches the prior positional inventory and is excluded from the
independent sample. NGC 1311 and ESO 362-G011 can have eleven
opposing pairs, but the worst deprojected beams exceed 16 arcsec.
The ring windows overlap. The two imaging candidates supply two
galaxies, not ten independent observations.

The primary common window uses radii 40, 72 and 104 arcsec,
the original triplet of the earlier screen. Using either other
radius or a refined geometry calls for an explicit selection
record. The axis ratios and position angles here come from
intensity second moments. A stellar mass map, the molecular
gas contribution, and independent constraints on disc projection
and noncircular flow are still needed. A coverage pass alone
does not establish baryonic matching or a useful gravity contrast.

[Per-window counts](summary.csv) · [Per-geometry ray masks](geometry.csv)
