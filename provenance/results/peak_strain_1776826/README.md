# Physical expansion on the two parent grids

At a = 0.020007157295234, fit a local linear velocity field with weights
proportional to gas mass times max(0,1-r^2/R^2)^3. Use physical offsets,
subtract the bulk motion, and add the expansion rate H of the respective
matter plus Lambda background to each principal rate. A second fit to the
full velocities checks this addition. The isotropic fit at l_PP reproduces
1776796 and 1776797 at R = 4.

The first filename label denotes the simulation, the second denotes the
IC selection, and the last is R in cells. The NPY columns give the
isotropic least-squares expansion divided by H, three ordered eigenvalues
of the symmetric velocity gradient divided by H (including expansion),
their mean, and the inward peculiar projection in km/s. The isotropic
fit and mean of eigenvalues need not coincide for an anisotropic cloud.

| Model | R (cells) | Lowest isotropic rate / H | Lowest principal rate / H |
|---|---:|---:|---:|
| LCDM | 2 | 0.818 | 0.743 |
| LCDM | 4 | 0.861 | 0.805 |
| QUMOND | 2 | 0.919 | 0.821 |
| QUMOND | 4 | 0.942 | 0.872 |

All fitted principal rates are positive at the 13,610 LCDM peaks, 54
QUMOND peaks and 8,192 random positions. Apertures overlap and the two
backgrounds differ. The windows extend to 23.2 and 46.3 physical kpc.
This leaves smaller scales unresolved and cannot identify a bound galaxy.
