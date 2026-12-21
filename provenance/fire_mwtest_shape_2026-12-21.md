# Does using all 14 radii help?

Only with good geometry in this experiment. For a thin disc prediction,
using all 14 radii with one free normalization improved the recovery
of both circular controls from 16 to 20 views when we knew the angles.
It left the count at nine when we estimated the angles from the light.
The improvement at known angles did not carry over to the gas rotation.

## Comparison

[Grammar 1800130](tools/rar_fire_mwshape.py) used the existing
[projected speeds](fire_mwtest_sky_2026-12-21.md) from three FIRE
galaxies at 60° inclination and 1 kpc FWHM, viewed from eight azimuths.
For each model and target we formed d = 2 log₁₀(V_target/V_model)
in 14 rings. The [three scores](fire_mwtest_shape_plan_2026-12-21.md)
are the absolute difference between the two interval means of d,
the rms of d after subtracting its overall mean, and the rms of d
with no adjustment. The latter assumes the absolute acceleration
scale is known. Each ring has equal weight. These are distances
between profiles, with no statistical noise model.

| Angles | Score | ΛCDM control correct | QUMOND control correct | Both correct | Gas closer to ΛCDM | Gas closer to ΛCDM if both correct |
|---|---|---:|---:|---:|---:|---:|
| From light | Two intervals | 12 | 21 | 9 | 11 | 5/9 |
| From light | Shape, 14 rings | 11 | 22 | 9 | 13 | 6/9 |
| From light | Absolute, 14 rings | 19 | 18 | 13 | 18 | 10/13 |
| Known | Two intervals | 18 | 22 | 16 | 16 | 10/16 |
| Known | Shape, 14 rings | 21 | 23 | 20 | 13 | 9/20 |
| Known | Absolute, 14 rings | 21 | 24 | 21 | 17 | 14/21 |

Each integer is a count out of 24 correlated views. The last column
uses only those where both injection directions succeeded. The two
sets of nine with inferred angles need not be the same views.
In m12i the number of paired successes fell from four to two with
all 14 rings after normalization. In m12m it rose from four to six.
It stayed at one in m12f.

## What if both models know every emitter position?

We also compared the gas directly with the circular injections
at the actual gas positions. This removes the thin disc approximation
from the templates. The controls now agree with themselves by
construction, so their recovery has no independent meaning.
With the true angles and all 14 rings, the gas was closer to the
native field in 14 of 24 views after normalization, and 19 of 24
with absolute calibration. Even perfect knowledge of the tracer
positions cannot force the gas to follow the circular speed.

[Main table](results/rar_fire_mwshape_1800130/headline.csv) ·
[Results by galaxy](results/rar_fire_mwshape_1800130/summary.csv) ·
[Every score](results/rar_fire_mwshape_1800130/views.csv) ·
[Geometry and motion residuals](results/rar_fire_mwshape_1800130/reference.csv)

The analysis independently recovered the earlier two-interval results
from all 6,048 sets of ring speeds. The 24 main views probe only three
simulated galaxies and have no added observational noise. The gas is
always drawn from the native ΛCDM simulation.
