# DDO 133 weak-response domain under curved gas profiles

Grammar job 1754053 ran [revision 5d842b8](https://github.com/kjhan0606/LagRamses/tree/5d842b8e3c9562aebfa00f6d9157412835cd409a)
on the six flagged DC14 comparisons from the [pressure test](../ddo133_gradient_1754035/README.md).
The two quadratic log-density fits set the radial slope p at each
target radius. The gas dispersion s is a constant trial parameter
from 0 to 10 km/s at 0.025 km/s intervals. In each background we use
V² = Vcirc² − p s² before calculating Ω, K and the linear response.
Each entry uses the unadjusted field before adding a halo oval.

The [diagnostics](products/diagnostics.csv) report the first sampled
dispersion failing either K/Ω > 0 or the 20 per cent bound on the
sum of the two velocity amplitudes. A blank means no failure by
10 km/s. At 8 km/s we record both component amplitudes at the
largest combined fraction and the minimum K/Ω over the rings.
The derivative variants use two or three points at each endpoint
and the same centred differences in the interior. The three-point
calculation must reproduce the parent validity flag for each source
and each profile after combining both laws and all meshes.

The [summary](products/summary.csv) counts the six configurations
on three meshes for each law. The QUMOND fields repeat when only
the halo offset differs. Counts do not measure independent evidence.
The 20 per cent limit is a screening convention for linear theory.
No observed velocities enter.

## Location of the threshold crossing

All six comparisons use the same QUMOND input, task 5 with extended
starlight and robust gas. Only the DC14 offsets change. At 8 km/s
all six DC14 predictions remain below the amplitude limit on all
meshes. K/Ω remains positive in both gravity laws. QUMOND reaches
the largest combined amplitude at 132 arcsec, an interior ring.
Changing the endpoint difference leaves the failure counts unchanged.

| Fit domain in arcsec | Mesh | Combined fraction at 8 km/s | First failing dispersion in km/s |
| --- | --- | ---: | ---: |
| 110 to 165 | base | 0.20147 | 7.775 |
| 110 to 165 | wide | 0.20057 | 7.925 |
| 110 to 165 | fine | 0.21130 | 5.725 |
| 88 to 187 | base | 0.19973 | 8.050 |
| 88 to 187 | wide | 0.19887 | 8.225 |
| 88 to 187 | fine | 0.20976 | 5.875 |

For the fine mesh with the six-ring fit the m = 2 and m = 4
amplitudes are 0.07837 and 0.13293. The sum is a conservative
envelope. It need not equal the peak of the real velocity field.
A crossing depends on the spatial mesh and the chosen cut. It
does not imply a dynamical instability or exclude QUMOND.
