# M 83 at the 144 arcsec LVHIS spacing

Grammar 1760319 at 34c65d83 used all 33 [LVHIS triples](../lvhis_na_1759984/screen.csv) at 144 arcsec spacing and the [THINGS images and centres](../m83_1759947/README.md). The [script](../../tools/m83wide.py) reproduced all 64 inner masks at the original radii before testing the wider apertures. The 32 arcsec test remains closed.

Each [row](screen.csv) counts 132 samples per weighting, from both origins, three rings and 22 directions. Positions can share pixels. An outside sample misses the image footprint. A missing inside sample has nonfinite or nonpositive integrated intensity. The [masks](rings.csv) require both opposing samples for each direction. No spectra or observed velocities enter.

Twenty triples fit wholly inside both images. Thirteen lose coverage at an edge. Natural weighting retains five complete triples with middle radii 296, 312, 328, 344 and 488 arcsec. Robust weighting retains none. Even the two closest cases at 296 and 312 arcsec lack six of 132 robust samples, all inside the footprint. The two reductions share observations.

Exclude this aperture design from the two-weight gravity comparison. This failure measures sensitivity to the imaging and coverage requirements. It gives no evidence against either gravity model and does not establish that the gas is absent. Verify the retained records with sha256sum -c artifacts.sha256.
