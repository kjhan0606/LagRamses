# How pressure and beam smearing affect two dwarf rotation curves

Pressure can reverse the sign of the predicted acceleration change.
Beam smearing alone preserves the sign for QUMOND and the two
transferred FIRE-2 dark matter distributions. A Burkert halo can still
reproduce the direction of the change. Neither resolved velocity profile
was used. Published global kinematic information was already known.

![Mock acceleration contrasts for DDO 47 and DDO 133](results/dwarf_beam_report_1799161/contrast.png)

[PDF](results/dwarf_beam_report_1799161/contrast.pdf) ·
[Ranges and matched differences](results/dwarf_beam_report_1799161/ranges.csv) ·
[Individual trials](results/dwarf_beam_1799145/contrasts.csv)

We used the [planned windows](dwarf_beam_plan_2026-12-21.md) and
[disc and halo prescriptions](dwarf_radial_2026-12-21.md).
S is the outer mean of log₁₀(V²/R) minus its inner mean. We used
120 and 135″ versus 195 and 210″ in DDO 47 and 66, 77 and 88″ versus
143, 154 and 165″ in DDO 133. For the mock observations V is the
deprojected first cosine coefficient of the H I line centroid.
Thin bars span the disc variants for the 104 pc force estimator.
Thick bars span the reference discs and symbols show their medians.
No range carries a probability weight.

## Results with both effects, before pressure correction

| Galaxy | QUMOND (dex) | Disc plus FIRE-2 halo (dex) | Burkert (dex) | Minimum paired QUMOND minus FIRE-2 (dex) |
|---|---:|---:|---:|---:|
| DDO 47 | −0.0053 to +0.1008 | −0.1115 to −0.0208 | −0.0536 to +0.0833 | +0.0430 |
| DDO 133 | −0.0233 to +0.1245 | −0.1162 to −0.0373 | +0.0273 to +0.1303 | +0.0675 |

Each pair shares the baryons, geometry, pressure prescription and
beam. If we allow these inputs to differ, the gap between the QUMOND
and FIRE-2 ranges shrinks to 0.0156 and 0.0139 dex respectively.
The QUMOND and Burkert ranges overlap in both galaxies. The Burkert
core radius was set using the inner QUMOND acceleration and the
donor mass before projection. This is a test of degeneracy.

With dispersions of 6 and 8 km/s, S stays positive for every QUMOND
disc. At 10 km/s, S becomes negative in 7 of 32 DDO 47 trials and
82 of 288 DDO 133 trials. Among the reference discs the counts are
0 of 4 and 3 of 32. These are sensitivity tests on two galaxies.
When we subtract the exact input pressure term at each ring centre
after beam convolution, all QUMOND values return above zero. All
transferred FIRE-2 values stay negative. The correction assumes the
true pressure profile is known.

## Calculation and checks on Grammar

* [1799107](results/dwarf_beam_dm_1799107/summary.json) sampled the
  dark force from m11b and m11q for DDO 47 and m11b for DDO 133.
  [1799112](results/dwarf_beam47_1799112/summary.json) extended the
  static DDO 47 solution. The original 112 samples agree exactly.
* [1799145](results/dwarf_beam_1799145/summary.json) reproduced all
  512 original circular contrasts within 1.8 × 10⁻¹⁵ dex. We added
  σ² d ln Σ/d ln R to V² for constant gas thickness and isotropic
  dispersion. We smoothed annular masses and areas separately with
  Gaussian FWHM equal to one or two major beam widths divided by cos i.
  No sampled pixel or ring in the beam footprints had nonpositive V².
  We fitted a constant, cosine and sine with H I intensity weights.
  The Gaussian response extends to five standard deviations.
* [1799161](results/dwarf_beam_report_1799161/summary.json) compared
  matched cases. Across all three models, the largest absolute shifts
  from pressure alone were 0.0429 and 0.1109 dex. Adding the beam
  changed S by at most 0.0037 and 0.0111 dex. Halving its width
  changed S by at most 0.0028 and 0.0082 dex. Changing the density
  smoothing width shifted S by up to 0.0041 and 0.0148 dex.
  Changing from 128 to 256 azimuths shifted S by less than
  2 × 10⁻⁷ dex in both galaxies.

The brightness templates already have finite resolution. We assumed
known geometry, circular streaming and constant dispersion. We omitted
warps, channel masks and noise. In DDO 133 the sensitivity to the
density smoothing scale alone is comparable to the gap between the
ranges. An independent estimate of the pressure gradient and its
uncertainty is needed before interpreting a sign. The FIRE-2 haloes
formed with different baryonic discs. These tests do not measure how
often matched cosmological simulations produce such profiles.
