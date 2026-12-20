# Can a spherical companion reproduce the static vector field?

Grammar 1793503 used 12b3738e and the four existing periodic solutions
for the DDO 154 mass profile. Before reading the vector components
the job reproduced the [radial measurements](../peak_ddo154_rings_1792345/)
byte for byte. The companion is an imposed Gaussian at D = 32 kpc,
not a measured neighbour. The input contains no observed velocities.

## Projection

Write x = R cos φ and y = R sin φ. Let g be the in-plane gradient of
the potential, positive outward for a central mass. The physical
acceleration has the opposite sign. At each position use the vector

    n = (y/D, 1 − x/D)
    S₂(R) = 2 meanφ [(n · g) sin 2φ].

This choice gives n · (x − D, y) = 0 pointwise for a companion at
(D, 0), regardless of its radial mass profile. The projection of any
central radial force is proportional to sin φ. A uniform acceleration
contributes only a constant and first harmonics. All these terms give
zero S₂ on full rings. The result includes any fixed central spherical
halo added to an axisymmetric disc.

A spatially linear field T (x, y) gives S₂ = k R², with
k = (Txx − Tyy)/(2D). Let g₀ be the mean radial gradient of the
isolated QUMOND disc on each ring. Define the squared error as the
mean of |Δg|²/g₀² over 512 azimuths and then over 12 equally weighted
rings. Cauchy–Schwarz bounds its square root from below by

    min_k rms_R [(S₂ − k R²) / (g₀ sqrt(2 (1 + R²/D²)))].

The denominator follows by averaging |2 n sin 2φ|². We fit k once
across all radii in physical units, before normalizing the residuals.
The test with a radial primary, a spherical companion, a constant
field and an independent tidal tensor leaves a residual below 2e−16
in the test units. Injecting a second harmonic violates the bound
for zero error as expected.

## Numerical results

| Cell width, box and refined region | S₂/g₀ at 7.639 kpc | Lower bound after a free tide |
|---|---:|---:|
| 250 pc, 256 kpc | 2.8954% | 0.3538% |
| 125 pc, 256 kpc | 2.9493% | 0.3503% |
| 250 pc, 256 kpc, wider refined region | 2.8968% | 0.3537% |
| 250 pc, 512 kpc | 2.9459% | 0.3571% |

The Newtonian disc plus companion gives a bound below 9e−8 in
fractional units in every configuration. At 125 pc, subtracting
the separate QUMOND fields of the disc and companion from the joint
solution gives 0.3499%. Halving the angular sampling changes S₂/g₀
by at most 7.1e−6 for the 125 pc combined field.

This is a lower bound for a discrete vector field with specified
centres. It is neither a rotation-speed difference nor an observational
significance. A halo that changes shape with the tide, a bar, other
companions or a different centre can violate the assumed force family.
A live ΛCDM zoom must test those effects. Periodic images and finite
resolution also enter the measured vector fields.
