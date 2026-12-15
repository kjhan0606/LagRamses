# NGC 2403 boundary sensitivity on the frozen pilot rings

The 12.8 to 16.0 kpc annulus in the THINGS and HALOGAS comparison
does not intersect the pilot rings. Use a separate static boundary
experiment. [Six rows](rings.csv) preserve all columns from Syntax
449879 in the order of the [pilot](../ngc2403_bend_data_1749496/bends.json)
with LF line endings. See [original checksums](sources.sha256).
The full input table has 64 radii, 54 with valid positive forces.
Each selected radius has all 64 azimuths in both AMR variants.
The original script checked the baryon profile hashes across the runs,
the AMR coverage masks and the 256 cubed effective grid. The table
uses trilinear interpolation and the median inward midplane force.

Only the radii and weights come from Grammar 1749496. Do not subtract
absolute accelerations from different jobs. Within 449879 use the
log10 ratio of AMR to uniform QUMOND acceleration, in dex. The old
and trial columns use disabled and enabled Newtonian boundary treatment,
respectively. Write the ratios in log units as e_i and the weights as
W_i, with indices starting at one. Each triple has zero weight sum.
The shift in balanced contrast therefore equals

    W1 (e1-e2) + W3 (e3-e2) + W4 (e4-e5) + W6 (e6-e5).

The following outward bounds in millionths of a dex follow directly
from the last two CSV columns and observation.weights. The intervals
only round the products for display and have no statistical meaning.

| Radius minus centre (kpc) | Old contribution | Trial contribution |
| --- | ---: | ---: |
| 1.06 minus 1.47 | 46 to 47 | −0.153 to −0.152 |
| 1.87 minus 1.47 | −42 to −41 | 0.171 to 0.172 |
| 1.97 minus 2.37 | −133 to −131 | 0.551 to 0.552 |
| 2.78 minus 2.37 | 279 to 280 | −1.002 to −1.001 |
| Sum | 150 to 155 | −0.433 to −0.429 |

The outer triple accounts for at least 146 millionths of a dex in
the old calculation. The inner triple contributes 4 to 6. The trial
reverses the sign and reduces the absolute shift by more than a
factor of 340. Both shifts are small compared with the 0.02146 dex
linear error scale from the independent-speed pilot scenario. The
comparison establishes sensitivity for one numerical contrast under
one prescribed source. The uniform solution can share discretization
errors with the AMR solution. Neither the physical force error nor
the error for a different stellar mass or evolving disc follows.
