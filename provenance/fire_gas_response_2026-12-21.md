# Gas redistribution at the same two baryonic accelerations in FIRE-2 m11b

We [asked](fire_gas_response_plan_2026-12-21.md) how much of the
[separation between the two branches of the RAR](fire_equal_acceleration_2026-12-21.md)
could change within the disc, with no replacement by a sphere. The
smaller radius in each pair gives the same mean Newtonian baryonic
acceleration as 10.25 kpc. We kept both accelerations fixed as we
changed the radial distribution of gas. This is an exploratory
calculation with the baryons of one simulated galaxy at redshift zero.

## Fixed mass and fixed forces

We held the stellar mass distribution, particle coordinates, centre and
disc axis fixed. Each of ten cylindrical gas annuli could change in mass
by up to 20%. The total gas mass inside the original 20 kpc spherical
aperture stayed at 8.015 × 10⁸ solar masses. We report the change in
log₁₀(g_outer/g_inner) in dex. Each g is the azimuthal mean of the
inward radial force in the original plane. The table gives the full
QUMOND result for each mass distribution. The last column gives
the full change between the two perturbations.

| Grammar job | Cell width | Inner radius | Minus | Original | Plus | Span |
|---|---:|---:|---:|---:|---:|---:|
| [1799322_0](results/rar_m11b_response_1799322_0/profiles.csv) | 125 pc | 8.25575 kpc | 0.02422 | 0.03101 | 0.03696 | 0.01274 |
| [1799322_1](results/rar_m11b_response_1799322_1/profiles.csv) | 250 pc | 8.18105 kpc | 0.02542 | 0.03183 | 0.03744 | 0.01203 |

For the [125 pc mesh](results/rar_m11b_response_1799322_0/annuli.csv),
the positive perturbation put more gas inside 6 kpc and at 9–12 kpc
and less gas at 6–9 and 12–20 kpc. The negative perturbation reversed
all ten changes. Each redistributes 7.47 × 10⁷ solar masses, measured
as half the sum of the absolute mass changes. The mean Newtonian
accelerations at both radii remain 8.281 × 10⁻¹³ m s⁻². The local
vector estimate gives −0.00045, −0.00106 and −0.00167 dex, respectively,
as the full QUMOND contrast increases. It applies ν to each Newtonian
vector before taking the azimuthal mean. A prescription using only
the mean radial baryonic acceleration gives zero contrast by construction.

The linear optimization used a separate direction for each mesh.
The fine pair spans 1.9943 kpc, just under the original 2 kpc
selection cut. We use this pair only to investigate the mechanism.

## Numerical method

The [derivative calculation](tools/rar_m11b_response.py) uses the
same periodic operators as the original 2048-direction root search.
Let P be the discrete Poisson inverse, D₄ the fourth-order centred
gradient, D₂ the second-order centred gradient and g = −D₄ Φ_N.
Define F(g) = (ν−1)g. The QUMOND potential is Φ_N − P D₂·F.
The vector h contains the derivative of the log ratio with respect
to the QUMOND potential, including both ring averages. Applying the
transpose of the field calculation gives

    h_N = h + D₄ · [J_F(g) D₂ P h].

Here J_F is the symmetric Jacobian of F. We apply the same Poisson
inverse and 250 pc Gaussian smoothing as in the forward model and
sample at each particle to transpose mass deposition. Summing over
each annulus yields ten derivatives. Two similar Newtonian derivatives
and the annular masses give the linear constraints. We maximize the
first-order response and then solve both full nonlinear systems.
Neither finite endpoint is a proven nonlinear extremum.

Centred differences with a step of 10⁻⁴ checked the constrained
direction and an unconstrained random direction. All four absolute
derivative errors were below 8 × 10⁻¹¹ dex per unit step on the
[fine](results/rar_m11b_response_1799322_0/checks.csv) and
[wide](results/rar_m11b_response_1799322_1/checks.csv) meshes.
This checks differentiation of the discrete solver. The full solutions
differ from linear extrapolation by up to 0.00046 dex at the endpoints.

## Same perturbation and fixed halo on three meshes

After seeing the mesh-specific results we [transferred](tools/rar_m11b_transfer.py)
the fine-grid perturbation without changing its radii, weights or
amplitude. We added the dark force of the original FIRE-2 particles to
the Newtonian field of each gas model. The dark component reproduces
the original sampled profile at 160 radii on each mesh. Its contribution
stays fixed by construction. We also used the [face flux calculation](outer_nonlocal_2026-12-21.md)
with two interpolation functions in the QUMOND source.

![Gas mass change and acceleration contrast in FIRE-2 m11b](results/rar_m11b_respfig_1799362/response.png)

[PDF](results/rar_m11b_respfig_1799362/response.pdf) ·
[All forces, circular speeds and log ratios](results/rar_m11b_transfer_1799337/transfer.csv)

The dotted vertical markers in the left panel locate the radii.
The right panel measures the change relative to the original gas
distribution for each model. Points within each group run from 256³
to 384³ to 512³ from left to right, with filled points on the fine
grid. The original disc gives zero for all points by subtraction.

[Grammar 1799337](results/rar_m11b_transfer_1799337/) gives the
following changes from the original log ratio in units of 10⁻³ dex.
Each pair gives minus and plus in that order.

| Cells and box | Original QUMOND | Face flux, simple | Face flux, exponential | Fixed dark halo |
|---|---:|---:|---:|---:|
| 256³, 64 kpc | −6.52 / +5.69 | −6.70 / +5.84 | −6.70 / +5.84 | −0.007 / +0.007 |
| 384³, 96 kpc | −6.39 / +5.57 | −6.57 / +5.72 | −6.57 / +5.73 | −0.007 / +0.007 |
| 512³, 64 kpc | −6.80 / +5.94 | −6.84 / +5.99 | −6.85 / +5.99 | 0 / 0 |

The coarser grids no longer fix the Newtonian forces exactly. The
largest shift in the baryon-only log ratio is 0.000092 dex. The
QUMOND response has the same sign on all three meshes. With the
original baryons, the total force with dark matter declines outward
(−0.07992 dex on the fine mesh), whereas QUMOND rises (+0.03101 dex).
Neither redistribution reverses this ordering.

This isolates sensitivity to the gas profile away from the two force
constraints. The zero response of the fixed halo on the fine grid
follows mathematically from these constraints. It provides no
independent evidence against ΛCDM. A live halo may change its
density when gas moves. We used static periodic fields and no
external acceleration. The simulations still need to address halo
response, tracer kinematics and galaxy-to-galaxy scatter.

Grammar 1799349 generated the first figure. Job 1799362 shortened
the vertical markers to clear the title. Both use the same transfer table.
