# G451 QUMOND radial gas flow at redshift 39

The verified QUMOND ring measurements in job 1913386 use peculiar
velocities after subtracting the bulk velocity within 2 proper kpc of
each density peak. We add the local Hubble speed `H(z) R` to the
density-weighted radial mean. The checkpoint cosmology gives
`H(39) = 3.784325 km/s per proper kpc`.

Fourteen of 18 rings satisfy the spatial resolution cut. Their mean
proper radial velocities are 1.0091 to 1.0151 times the Hubble flow.
The peculiar radial means are positive. The median gravitational
acceleration relative to the centre points outward in all 14 resolved
rings. Each of the 64 azimuths on every resolved ring has nonpositive
inward differential acceleration. The velocity statistic measures
the mean gas flow around three centres in the same QUMOND output.

`verified_info.txt` lists the cosmology fields from `info_00005.txt`.
We verified the original file against the [checkpoint digest](checkpoint_info.sha256)
of Grammar job 1910324 before extracting the fields. The ring measurements come
from [the archived diagnostic](../g451_z39_q_diagnosis_1913386/) at
revision `5c42d8b190444ee2d4488066478d591bbfd42b24`.

```sh
python3 measure.py ../g451_z39_q_diagnosis_1913386/result.json verified_info.txt
```
