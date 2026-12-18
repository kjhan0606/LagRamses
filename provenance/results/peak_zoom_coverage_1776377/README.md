# CDM sampling on the L8 analysis grid

Grammar 1776377 counted particles by initial mass and by local AMR
level. It also assigned mass to the periodic 256³ grid with cloud-in-cell
weights. The apertures include base cells whose centres lie within the
specified number of grid spacings of the target.

| Radius | Fine centres | Coarser centres | Coarse mass by centres | Coarse mass by CIC |
|---|---:|---:|---:|---:|
| 2 | 9,890,778 | 0 | 0 | 0.3664% |
| 4 | 31,772,612 | 1,274,048 | 55.5749% | 55.4276% |

Every fine particle in the inner sample sits at L14 or above. In the
larger sample 71,369 fine particles sit on coarser cells. The outer
aperture mixes mass resolutions. Neither CIC fraction is a force error
or a measurement of the native AMR deposition kernel.
