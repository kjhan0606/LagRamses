# Gas mass in the fixed Group 434 volume from z = 94.52 to 85.87

Grammar job 1774920 used revision faf300a8. The six existing zoom
snapshots span a = 0.01046884562 to 0.01151114804. We summed gas mass
from AMR leaves in the same 15,116 comoving parent cells at both epochs.
The growth statistic is (final mass − initial mass) / initial mass
within each model. Code mass units differ across cosmologies.

| Model | Input jobs | Gas mass change | Cells gaining mass |
|---|---|---:|---:|
| LCDM with CDM particles | 1765207, 1765633 | +0.059336% | 7785 |
| QUMOND | 1764616, 1765622 | −0.033752% | 0 |
| Newtonian baryons | 1765503, 1766352 | −0.003933% | 0 |

The two baryon-only runs share the initial gas fields and background.
The fractional loss was 8.58 times larger with QUMOND. The initial flow
already pointed out of this region in the baryon-only fields. The
different force law amplified the decline over this interval. LCDM
also changes the transfer functions, expansion, matter content and
numerical settings. The LCDM endpoints here come from separate
sinkless runs. The later comparison uses the full hydro model.

At 511 periodic translations, the two baryon-only changes have Pearson
r = 0.986 and opposite signs at 14 positions. Neither model lost a larger
fraction at any translation. In LCDM, 310 positions grew less than the
target. The QUMOND minus LCDM difference itself was smaller at 181
positions. The target therefore stands out for baryon-only depletion
but its contrast with LCDM is well inside the distribution.
Translations share long waves and differ in refinement. They supply
descriptive ranks only. This LCDM-selected region does not track
individual gas parcels, a bound halo or a galaxy rotation curve.

Grammar 1774953 ran provenance/tools/g434_growth_check.py. All six
masses agreed to relative tolerance 1e-10 with the momentum-grid
reductions 1766394 and 1766403. The four QUMOND and LCDM masses also
agreed with direct regional sums in 1765213 and 1765635.
Run sha256sum -c artifacts.sha256 here to check the compact archive.
The full run directory is /gpfs/kjhan/RAR_QUMOND/analysis/g434_growth_pair_1774920.
Job 1774937 depends on 1767891 and compares z = 85.87 to 65.58.
