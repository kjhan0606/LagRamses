# Can gas rotation recover the outer acceleration contrast?

The [stellar mass experiment](fire_mwtest_mass_2026-12-21.md)
showed that even the intrinsic gas rotation can reverse the sign of
a radial difference. Here we projected the same three galaxies at
their **original stellar masses**. No stellar mass or inclination
was fitted to the rotation curve. We assumed the centre, systemic
velocity and unconvolved projected brightness were known.

## What we measured

Each test uses a gas velocity map and two maps in which circular
motion replaces the velocity of each gas particle. For the circular
controls we used separately the original Newtonian field with the
simulated dark halo and the QUMOND field for the same baryons. The
particles keep their original heights. We compared each map with
two thin disc models convolved with the same beam. The predictions
use the radius inferred on the sky, which can differ from the true
cylindrical radius of the emitting gas.

For each target T and model M we measured

    C(T,M) = 2 [mean_outer log₁₀(V_T/V_M) − mean_middle log₁₀(V_T/V_M)].

The middle interval contains six rings from 7.25 to 9.75 kpc. The
outer interval contains eight from 10.25 to 13.75 kpc. A common speed
scale cancels. We called the model with smaller absolute C closer.
Differences below 0.0001 dex counted as ties. All views count, including
failed measurements. The result measures recovery of one radial
contrast and does not rank the full rotation curves.

## Main case

We used a 1 kpc beam at inclination 60° and inferred the disc angles
from the brightness map. For each of the eight viewing azimuths,
we asked whether the two circular controls both returned their input
model. We then checked which model came closer to the original gas.

| Galaxy | Median inferred inclination | ΛCDM control correct | QUMOND control correct | Both correct | Gas closer to ΛCDM, all views | Gas closer to ΛCDM when both correct |
|---|---:|---:|---:|---:|---:|---:|
| m12i | 53.85° | 5/8 | 7/8 | 4/8 | 4/8 | 2/4 |
| m12f | 51.77° | 1/8 | 8/8 | 1/8 | 2/8 | 0/1 |
| m12m | 57.94° | 6/8 | 6/8 | 4/8 | 5/8 | 3/4 |

Both controls succeeded in only 9 of 24 views. The two directions
of misclassification are asymmetric. We recovered the original
Newtonian control in 12 views and the QUMOND control in 21.
In m12f, seven of eight original circular controls looked closer to
QUMOND. The apparent QUMOND preference in six of eight gas maps
therefore gives no evidence for a different gravity law. Across the
nine views in which both controls succeeded, the gas favoured the
original field in five and QUMOND in four. No tie or failed extraction
occurred in the full set of trials.

![Outer contrast relative to QUMOND at eight viewing azimuths](results/rar_fire_mwskycompare_1800058/contrast.png)

[Figure PDF](results/rar_fire_mwskycompare_1800058/contrast.pdf).
The plotted value is C(T,QUMOND) for the three targets. The upper
row infers the disc geometry from the light and the lower row uses
the true angles. The circular targets include the vertical distribution
of the gas. The comparison models assume a thin disc. Even the
QUMOND control can therefore give a nonzero contrast against QUMOND.
Classification compares distances to both models. Zero is not the
decision boundary.

## Geometry, resolution and gas motion

At the true angles, the number of views in which both controls
succeeded rose to 6, 4 and 6 for m12i, m12f and m12m. Among these
16 views the gas favoured the original field in 10. In m12f the original circular
target was still misclassified in four of eight views. Knowing the angles cannot
fully correct the projection of a thick disc through a thin model.

| Geometry | Inclination | 0.5 kpc beam | 1 kpc beam | 2 kpc beam |
|---|---:|---:|---:|---:|
| Inferred | 45° | 14 | 14 | 16 |
| Inferred | 60° | 9 | 9 | 10 |
| Inferred | 75° | 3 | 3 | 2 |
| Known | 45° | 20 | 21 | 23 |
| Known | 60° | 15 | 16 | 18 |
| Known | 75° | 3 | 3 | 2 |

Each entry counts views out of 24 that recovered both circular
controls. Reducing the beam width alone did not reliably improve
recovery. At 75° even known angles gave at most three successes.
The inclination trend motivates a forward model with a vertical
gas distribution and independently constrained geometry. It does
not establish an optimal cut for a new survey. The [SPARC screen](fire_mwtest_sparc_2026-12-21.md)
found no independent counterpart robust to all three distances.
We should not use this contrast alone to decide between gravity laws.

## Reproducibility and limits

[Grammar 1800050](tools/rar_fire_mwsky.py) read gas from the same
pinned files and verified the mass, particle count and neutral gas
axis. The [prior choices](fire_mwtest_sky_plan_2026-12-21.md)
include the two alternative inclinations, two other beam sizes and
all coverage cuts. The archive contains the measured ring speeds
for [m12i](results/rar_fire_mwsky_1800050_0/recovered.csv),
[m12f](results/rar_fire_mwsky_1800050_1/recovered.csv) and
[m12m](results/rar_fire_mwsky_1800050_2/recovered.csv).

[Job 1800058](tools/rar_fire_mwskycompare.py) independently recalculated
each accepted contrast from the squared speed divided by radius.
It also checked every failed case. The 1,296 rows represent three
velocity fields, two geometry estimates, three beams, three inclinations
and eight azimuths in just three galaxies. These are correlated tests.

[All counts](results/rar_fire_mwskycompare_1800058/counts.csv) ·
[Paired controls](results/rar_fire_mwskycompare_1800058/paired.csv) ·
[Individual views at 60° and 1 kpc](results/rar_fire_mwskycompare_1800058/primary.csv)

These maps use the mass times the neutral hydrogen fraction as a
brightness proxy. We have not applied a spectral selection, line
noise or a survey mask. True gas orbits come from the original ΛCDM
simulation. The QUMOND injection is a kinematic control. The experiment
does not compare two hydrodynamic formation histories and cannot
provide confidence levels for observed galaxies.
