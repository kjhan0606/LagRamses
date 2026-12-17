# Finer-grid validation of the narrow local Gaia forecast

Grammar 1766839 finished in 4 min 30 s with exit 0 and verified
the input and result checksums. It uses the two best paired and
independent-subtraction geometries from the registered blind search.
The results do not read Gaia accelerations.

The 512/768/1024 spectral and quadrature settings are compared
with 768/1152/1536, and the latter are repeated on a wider radial
domain. The quadrature uses 24 nodes per aperture dimension.
Uniform volume weights and two exponential tracer profiles use
the same nominal support. The exponential examples use a
2.35 kpc radial scale and 0.3 or 0.9 kpc vertical scales.
The two apertures may use different positive weights. In the
additional four local mass-model variants the stellar and compact
object normalization varies by ±7 percent or the gas density by
±10 percent with all scale lengths fixed. The variations
represent independent sensitivity cases, motivated by the
component surface-density uncertainties in Table 3 of
[Lim et al. (2025)](https://doi.org/10.1088/1475-7516/2025/01/021).

Worst independent-subtraction contrasts in units of
1e-11 m/s²/kpc, for the nearly spherical candidate at
(R,z)=(9,1.5) and (8,2.5) kpc with uniform volume weights:

| Grid | 14 registered models | 18 models |
| --- | ---: | ---: |
| Fine | +0.00607940 | −0.00708839 |
| Higher | +0.00607893 | −0.00709007 |
| Higher, extended | +0.00607893 | −0.00709007 |

The 10 percent increase in the local gas normalization supplies
the largest baryonic difference in the expanded uniform-weight
set. The positive registered margin disappears when the measured
total field and the Newtonian subtraction may come from different
members of the expanded set. With the original 14 models, varying
the aperture weights changes the independently subtracted margin
from −0.01471 to +0.03017. The same variations with 18 models give
−0.01694 to +0.00357. Even the small positive weighted case does
not establish robust separation against the full weight
sensitivity. All statements condition on the specified finite
source templates and matched angular/vertical supports.

The best outer pair from the first search uses (11,0.5) and
(9,1.5) kpc. The paired contrast remains at least +0.33650
for uniform weights in the higher extended solve. The independent
subtraction has a worst contrast of −0.63204 in the expanded
family. The geometry search found no other independent positive
case under the registered uniform-weight models. Expanding the
models cannot improve a minimum over the earlier models.
The two forecasts motivate independent baryon mass and tracer
kernel constraints before opening the target accelerations.
