# DDO 168 H I bend under two inclination assumptions

Grammar 1755662 at a0d9b87 uses [Johnson et al. 2015, Table 1](https://arxiv.org/pdf/1504.06673#page=4) for the H I centre (13h14m27.3s, +45d55m37.3s), inclination 46.5 deg and major-axis position angle 275.5 ± 5.8 deg. This development diagnostic explicitly uses a published kinematic geometry. No observed rotation curve is fitted. The two [IRAC centres](../ddo168_light_1755630/README.md) were frozen before this comparison.

We retain the [three physical radii and force assumptions](../ddo168_force_1755584/README.md). Each map weighting and stellar centre has 24 matched settings from three position angles modulo 180, two apertures, two beam sizes and two softenings. The first step varies inclination from 63 to 46.5 degrees at fixed photometric centre. The second moves to the H I centre at 46.5 degrees. The common H I endpoints repeat across both stellar comparisons. These are correlated sensitivity tests.

Changing inclination shifts the contrast by 0.0200 to 0.0267 dex in median absolute value across the four comparisons. Moving to the H I centre at 46.5 degrees shifts it by 0.00036 to 0.00129 dex. At 46.5 degrees all sampled combinations yield negative H I contrast. At the H I centre the median values are -0.0251 dex for natural weighting and -0.0320 dex for robust weighting. At 63 degrees the sign depends on the choices, particularly for natural weighting.

The middle log H I acceleration at 2.06 kpc lies below the interpolated endpoint values in the published geometry. This does not establish a feature in the total force or velocity. Retain both inclinations for stellar and gas field modelling. Any comparison to velocities must consistently project the models and account for the kinematic origin of the geometry.

[Paired effects](products/effects.csv) · [Individual cases](products/geometry.csv) · [Centres](products/positions.csv)
