# External ring geometry before any further velocity analysis

Grammar 1756881 at c0e72556. Among the ten galaxies, DDO 47 and
DDO 133 alone admit any triple at the nominal published beam and
inclination under this conservative spacing rule.

| Galaxy | Rings in range | Published beam | Largest usable beam | Passing triples |
|---|---:|---:|---:|---:|
| CVn I dwA | 4 | 10.9 | 3.27 | 0 |
| DDO 47 | 7 | 16.1 | 17.87 | 1 |
| DDO 52 | 10 | 11.8 | 10.30 | 0 |
| DDO 53 | 1 | 6.3 | — | 0 |
| DDO 101 | 5 | 8.3 | 3.66 | 0 |
| DDO 133 | 10 | 12.4 | 17.12 | 20 |
| DDO 210 | 0 | 16.6 | — | 0 |
| DDO 216 | 1 | 16.2 | — | 0 |
| NGC 1569 | 6 | 15.0 | 5.86 | 0 |
| UGC 8508 | 4 | 15.0 | 1.91 | 0 |

Beam widths are in arcsec. Do not transfer the pass flags to maps with a
different beam. In particular, DDO 47 has a single triple at 120, 165 and
210 arcsec. The [18 arcsec common images](../ddo47_outer_1756508/README.md)
exceed the nominal ceiling. DDO 52 retains its [earlier registered
score](../ddo52_score_1662465/README.md) under its own protocol.

## DDO 133 joint check

At 42.6 degrees four of the twenty DDO 133 triples remain geometrically
eligible. Cross-referencing their angular radii with the [existing
signed contrasts](../dwarf_native_sign_1755497/products/sign.csv) gives
the following ranges in dex over 16 maps and the halo offsets at M/L 0.5.

| Radii (arcsec) | QUMOND minus NFW | QUMOND minus DC14 |
|---|---:|---:|
| 66, 110, 154 | −0.0328 to +0.0060 | −0.0357 to +0.0005 |
| 66, 110, 165 | −0.0284 to +0.0137 | −0.0344 to +0.0039 |
| 66, 121, 165 | −0.0129 to +0.0169 | −0.0214 to +0.0052 |
| 77, 121, 165 | −0.0037 to +0.0185 | −0.0125 to +0.0071 |

The force ranges use the existing nominal geometry. Only the spacing
test varies inclination. Even at nominal geometry all four ranges
cross zero in both families. No robust signed triple emerges from this
intersection. Keep the resolved speeds withheld. Further work should
evaluate a joint prediction through the actual beam, or seek a different
resolved sample, before committing to any new velocity score.

## Selection and interpretation

Use all ten principal ring tables outside the two arcminute SPARC
crossmatch in the [original screen](../rar_feature_sample_20261203/README.md).
Keep the original distances. The analysis reads the angular and physical
radii only. Published global kinematics were visible during literature
review. No resolved speed profile entered the test.

For each galaxy require tabulated radius at least 1 kpc. Apply the
[existing DDO 47 inner limit](../ddo133_public_inputs/README.md) of
120 arcsec as well. For each increasing triple a, m, c in arcsec,
the maximum allowed sky beam major FWHM is

    min(m - a, c - m) cos(i) / 2.

This gives two conservative deprojected beam widths in each gap.
It bounds the worst direction without requiring the beam position
angle. The [geometry table](products/geometry.csv) reports the maximum
of this quantity over triples and retains all ties. A blank ceiling
means fewer than three eligible radii. An optimal set can fail at the
available resolution. The table counts all qualifying combinations,
including overlapping ones. It does not rank their scientific utility.

Use the beam for the actual published reduction and the inclination
spread from [Iorio et al., Tables 1 and 2](https://arxiv.org/html/1611.03865#S2.T1).
Use the tabulated inclination in the archived ring metadata as the
central value. The two shifts test sensitivity, with no probability
assigned. Low-inclination errors can be underestimated. The rule does
not establish velocity independence, angular coverage, usable signal,
lack of noncircular motion, or convergence of a mass model. A different
beam requires a matched reduction of the underlying observations.
