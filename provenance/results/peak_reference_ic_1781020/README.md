# Reference-amplitude parent inputs at redshift 99

Grammar 1781020 generated two 256³ GRAFIC sets with the archived
lagMUSIC executable and the [pilot](../peak_parent_music_1772889/)
white noise and signed transfers. The box spans 100 comoving Mpc/h.
The [lagCAMB power check](../peak_camb_power_1781005/) sets the
MUSIC normalization to 3.14114237836e−11 for As = 2.1e−9 at
0.05 per Mpc and ns = 0.965. The explicit force_pnorm controls the
amplitude. The legacy sigma_8 line is not used to set the amplitude.

We also use aH/h from each transfer background to convert the velocity
divergence. For the baryon-only GR seed this leaves the conversion
unchanged at 241.91568 km/s per Mpc/h. For LCDM it changes from
561.24855 to 569.40428 km/s per Mpc/h. Both changes matter when
comparing evolved systems to the pilot.

| Field | New rms / pilot rms |
|---|---:|
| Gas density contrast in either model | 1.01932243 |
| Gas velocity in the baryon-only seed | 1.01932243 |
| LCDM gas and CDM velocities | 1.03413460 |
| CDM displacement | 1.01932243 |

The real-space residual after the predicted scaling is below 3.67e−8
in relative norm for all 14 fields. Independent Fourier synthesis
from the signed tables gives relative errors below 1.33e−7 away
from zero and Nyquist planes. Both manifests passed on Grammar.
Raw data remain in /gpfs/kjhan/RAR_QUMOND/initial_conditions/peak_reference_ic_1781020.
This archive contains configuration files, hashes and diagnostics.

These are uniform initial fields. The baryon-only seed assumes GR
before the switch to QUMOND. The finite box excludes long modes,
and neither the common phases nor this normalization establishes
a matched galaxy or a self-consistent relativistic MOND cosmology.
