# DDO 47 radial support in the coarse parent

Grammar 1757146 at c5b9a01c read the 256³ z=0 DMO snapshot once for the particle analysis. The [ranked sample](../dwarf_trace_all_1756982/README.md) comprises twelve distinct groups from the M/L 2 trial only. No DDO 133 group qualified. This run reads no observed velocities.

At 5.2 Mpc the outer bend samples 120, 165 and 210 arcsec (3.03, 4.16 and 5.29 kpc). Count all particles in spherical shells open at the smaller radius and closed at the larger. At the HOP centre eight of twelve groups have at least one empty shell. One lacks particles in both. Even the most populated group has only six particles inside 5.29 kpc at this centre. Each particle represents 1.209 × 10⁸ solar masses.

| Group | HOP | Density peak | 64 neighbours | 128 neighbours | 256 neighbours |
|---|---:|---:|---:|---:|---:|
| 973 | 2 | 2 | 3 | 3 | 4 |
| 1059 | 2 | 8 | 11 | 12 | 6 |

Entries count particles in the union of the two shells. The density peak is a particle by construction. Its central particle contributes to enclosed counts but to neither shell. The five choices are correlated. Retain both candidates for resolution testing without selecting on apparent force shape.

All particles within twice the HOP R200c were present in the corresponding trace. The complex quadrupole acceleration in the box xy plane within that same cutoff radius around each centre agreed with direct kernel summation to a maximum absolute difference of 1.87 × 10⁻¹³ (km/s)²/kpc. This tests the summation implementation. The parent has no physical disc orientation and cannot establish the abundance of halo shapes that mimic QUMOND. Measure resolved forces and their differences at matched physical radii in the zooms.

[Counts](products/centres.csv) · [Summary](summary.txt). Grammar 1757165 repeats the test with all seven DDO 47 radii. Job 1757166 requires successful 512³ tracing by 1756990 and will use the ranked subset of four dwarf targets.
