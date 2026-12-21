# Baryonic coverage of the simulated discs in SPARC

Only three of 175 galaxies had a baryonic acceleration profile that
could match any of the three simulated discs over both radial intervals
at the catalogue distance. None passed at all three distance choices
with a common mass model. This result concerns the coverage of the
simulations. It does not compare observed velocities with either theory.

## Search at the catalogue distance

[Grammar 1800070](tools/rar_fire_mwsparc.py) applied the
[specified cuts](fire_mwtest_sparc_plan_2026-12-21.md). For every sampled
radius between 7 and 14 kpc the ratio of SPARC to simulated Newtonian
baryonic acceleration must lie between 10^(−0.05) and 10^(0.05).
We used only the radius and signed gas, disc and bulge contributions
from the SPARC mass models. The [input manifest](results/rar_fire_mwsparc_1800070/parents.sha256)
identifies the source files. The FIRE profiles use the 512³ solutions
in [job 1799867](fire_mwtest_2026-12-21.md).

| Sample | Adequate radial coverage | Nominal mass model | Some common mass model | Whole mass range |
|---|---:|---:|---:|---:|
| Full catalogue | 17 | 2 | 3 | 0 |
| Outside the earlier 99 and specified exclusions | 5 | 0 | 1 | 0 |
| Full catalogue, three distances | 9 | 0 | 0 | 0 |
| Outside the earlier 99 and exclusions, three distances | 3 | 0 | 0 | 0 |

The counts refer to unique galaxies. At the catalogue distance the
nominal and possible counts for the full catalogue stay at two and
three for 0.03 dex. They rise to three and four for 0.10 dex.
[Counts](results/rar_fire_mwsparc_1800070/counts.csv) ·
[Coverage per galaxy](results/rar_fire_mwsparc_1800070/coverage.csv) ·
[All comparisons](results/rar_fire_mwsparc_1800070/fits.csv)

## Why the three candidates do not pass

[Grammar 1800074](tools/rar_fire_mwsampling.py) checked which
[radii](results/rar_fire_mwsampling_1800074/sampling.csv) fail and
repeated the mass test even with incomplete sampling. At a fixed
angular position the inferred baryonic acceleration stays fixed as
distance changes. Its physical radius moves along the simulated curve.

* NGC 6195 matches m12m at the nominal mass coefficients with maximum
  mismatch 0.0210 dex. At 140.6 Mpc the first point in the inner
  interval lies at 8.075 kpc, beyond the 8 kpc limit. Separate
  coefficients can fit m12m at each distance, but no common vector
  works at all three.
* UGC 02953 matches m12m to 0.0186 dex at nominal masses. At 21.45 Mpc
  the outer interval ends at 12.467 kpc and contains a 1.547 kpc
  gap. At 11.55 Mpc the mass range cannot match m12m.
* NGC 7331 is the only candidate outside the earlier 99. At 14.7 Mpc
  its nominal maximum mismatches are 0.2151 and 0.1998 dex for m12i
  and m12f. Matching within 0.05 dex requires disc mass-to-light ratios
  of 0.300–0.341 and 0.322–0.354 respectively within the allowed box.
  At 16.2 Mpc the last outer point lies at 12.938 kpc and neither
  simulated profile fits even the available points.

The [coefficient bounds](results/rar_fire_mwsampling_1800074/limits.csv)
are marginal ranges. Their endpoints need not occur together. No
single vector fits any of the seven nominally feasible galaxy pairs
at all three distances, even if we waive the coverage rule. Each
galaxy has one physical distance. Failure of this demanding robustness
test does not exclude a match at its actual distance.

The two nominal matches belonged to the previous 99-galaxy analysis.
The search does not establish that NGC 7331 is blind. We have no basis
to designate any of the three as an independent observational test
of this simulated signal. A velocity comparison would require each
galaxy's own baryon maps, angular resolution and geometry.
