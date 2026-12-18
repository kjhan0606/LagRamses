# Initial gas contrasts on three baryonic mass scales

Grammar 1775855 supersedes the failed TSV read in 1775827. It verified
both IC manifests and reproduced the earlier wide L13 density and
velocity contrasts at 10^8, 10^9 and 10^10 solar masses. The two flux
divergence calculations agreed within the tolerances in peak_mass_depth.py.

The galaxy names select only a mass scale (stellar M/L 0.5 plus 1.33 HI).
All measurements use one l_PP site at z = 99. The statistic subtracts the
mean within 2R from that within R. The velocity column gives the norm
after subtraction. Compression uses minus the divergence of gas mass
flux in the frame of the bulk gas within 2R, normalized by cosmic mean
gas density. Positive values indicate stronger compression in the inner
average relative to the larger aperture.

For the DDO 154 mass scale, the LCDM density contrast changes from
-0.007831 to -0.008750 between wide and compact L13 (about 12% of
the wide magnitude). Inside the compact hierarchy it changes to
-0.008735 at L14 (about 0.18% of the compact L13 magnitude).
The compression contrast is also negative at all three samplings.
At the other two galaxy mass scales both LCDM contrasts are positive.
The baryon-only input has positive contrasts at all three scales.
Its nested density shifts fall below the changes seen when varying
quadrature. The final column reports sensitivity, not an error bound.

Higher-level caches differ across hierarchies. Compare levels in one
hierarchy before drawing conclusions about spatial sampling. These are
initial fields before the gravity step. Neither the sign difference nor
the amplitude ratio measures a QUMOND force or a galaxy rotation curve.
