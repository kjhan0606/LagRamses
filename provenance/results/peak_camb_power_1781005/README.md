# Direct normalization check with lagCAMB

Grammar 1780996 stopped before execution because the selected revision
lacked the reference JSON. Job 1781005 used a7f41973 and verified the
archived GR lagCAMB binary against the z99 L13 manifest. It requested
linear baryon auto power in (Mpc/h)^3 and the matching baryon density
transfer at z = 99 with As = 2.1e−9 at 0.05 per Mpc. The ratio
Pbb / [(2π)^3 k^ns Tb²] directly checks the [conversion](../peak_seed_force_modes_1780986/).

| GR seed | Samples | Median normalization | Maximum relative difference from formula |
|---|---:|---:|---:|
| LCDM | 209 | 3.14114239e−11 | 5.65e−8 |
| Baryons alone | 208 | 3.14114238e−11 | 5.70e−8 |

The pilot MUSIC settings imply 0.962447 times the reference power
for either seed at fixed transfer. This check uses approximately
0.063–2.02 h/Mpc and the same transfer in numerator and denominator.
It checks units and amplitude conventions only. It cannot test the
accuracy of the high-k transfer or supply a relativistic MOND model.
