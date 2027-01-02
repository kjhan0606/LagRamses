# G451 at redshift 29

One ΛCDM gas peak contracts on both scales tested. Neither zoom
has formed stars or shows a coherent rotating gas disc. The two
backgrounds reach the same scale factor after different elapsed
times from redshift 99 (87.69 and 221.63 Myr respectively). This
comparison alone cannot isolate the effect of the force law.

| Measurement | ΛCDM | QUMOND |
|---|---:|---:|
| Mean gas density relative to the cosmic mean in 2,015 parent cells | 1.0651 | 0.9717 |
| Change in that ratio since redshift 39 | +1.72% | −1.80% |
| Strict gas peaks in the common search region | 1,476 | 0 |
| Peaks contracting at both radii | 1 | 0 |
| Cumulative stellar births | 0 | 0 |
| Mean azimuthal speed at 8 proper kpc, signed (km/s) | −0.423 | +0.0014 |
| Azimuthal dispersion there (km/s) | 4.525 | 0.182 |
| Mean proper radial velocity there (km/s) | +32.18 | +20.07 |

The [local search](../g451_local_gas_1924435/README.md) covers
8,091,988 common level-12 cells. At cell (2066, 2019, 2000) the
ΛCDM gas reaches 6.05 times the mean density. The fitted rates in
units of H are −0.506 and −0.142 within 0.603 and 1.206 proper kpc.
Neither run had such a peak at [redshift 39](local/z39.json).
The mask varies with epoch. Instantaneous contraction does not
establish binding or identify a galaxy progenitor.

The velocity rows use each model's tag centre. Across all six centre
profiles, the magnitude of mean azimuthal motion falls below both
the azimuthal dispersion and the rms proper radial velocity at all
36 samples. At the tag centres the resolution cuts admit radii from
0.5 kpc in ΛCDM and 2 kpc in QUMOND through 8 kpc. The rotation
radius remains undetermined. The [profiles](rotation/rotation.json)
include the Hubble flow in the proper radial component.

Run python3 verify.py here to check the tables against the archived
samples and [submission plan](forward/plan.json). The [queue record](accounting.txt)
shows both jobs awaiting priority. The next estimates cover only
redshift 29 to 24, with 4.36 hours for ΛCDM and 3.76 hours for QUMOND
excluding queue time. Job 1927800 depends on both integrations.
