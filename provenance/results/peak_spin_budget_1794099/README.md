# Gas angular momentum in an open comoving volume

At two early epochs we measure the gas moment relative to the weighted
centre of mass and bulk peculiar velocity. The centre of the spherical
window stays at the registered zoom location. The mass centre of the
gas inside can move. We use the same taper as in
[the initial comparison](../peak_seed_spin_1794080/). For a comoving
radius R in mesh units its weight is w = max(1 − |x|²/R², 0)³.

## Derivative of the specific moment

Use supercomoving code time and positions x in box units. Write M for
the integral of ρw and angle brackets for an average with weight ρw/M.
Define r = x − ⟨x⟩, u = v − ⟨v⟩ and j = ⟨r × u⟩. The continuity and
Euler equations for gas without mass sources give

    d j/dτ = ⟨r × g⟩
           + ∫ ρ (v · ∇w) (r × u − j) dV / M
           + ∫ P r × ∇w dV / M .

Here g is the code acceleration. The derivative of the weight along
the flow uses the full velocity v because the window is fixed. The
term in −j accounts for the change in M. Derivatives of the two
weighted means drop out because ⟨r⟩ and ⟨u⟩ vanish. Integrating the
pressure force by parts gives the last term. The taper makes the
outer boundary term vanish. The pressure term can be nonzero if
the gas centre differs from the window centre.

The [analysis](../../tools/peak_spin_budget.py) works in cells and
includes the factor 1/Δx on flux gradients. The angular momentum unit
is the product of physical cell width and peculiar velocity unit.
The factors of scale factor cancel and the script verifies this at
both epochs. To compare models it subtracts vectors before computing
their lengths. The models reach the same scale factors at different
proper times.

## What the residual tests

The primary estimate uses the analytic window gradient and trapezoidal
integration in code time. The alternate gravity estimate interpolates
the endpoint force moments after removing the a³ factor for physical
acceleration. The weights integrate over each model's expansion history.
We also difference mass and momentum fluxes with second and fourth
order centred stencils and differentiate the normalized moment
directly. These estimates share the same snapshots. None records
the actual numerical fluxes through cell faces at every step.

The residual is measured change minus the three integrated terms.
It includes errors from time sampling, spatial differentiation and
the numerical evolution. In particular, a small solver residual
cannot bound force errors near AMR interfaces. Differences between
the estimates test sensitivity and do not give confidence intervals.
A small residual at two epochs alone cannot establish convergence.

The tests check rigid rotation, a known torque, a translating shear
flow and the moment derivative obtained by perturbing mass and
momentum together. At l_PP the first moment vectors for all three
models at radii 16 and 32 cells must also reproduce job 1794080.

## First site, l_PP

[1794099](report.txt) spans a = 0.01007596192 to 0.01169987779.
We define D = j(QUMOND) − j(ΛCDM). Columns two and three give
the lengths of D at each endpoint in kpc km/s. The fourth column
gives the length of the vector change ΔD. For each contribution C
the signed projection is C · ΔD / |ΔD|². The last column gives the
length of the residual vector divided by |ΔD|. Projections may
cancel and cannot be interpreted as variance fractions.

| R (cells) | Initial | Final | Change | Gravity projection | Transport projection | Relative residual |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 0.004357 | 0.005478 | 0.001132 | 0.480 | 0.535 | 10.9% |
| 32 | 0.010213 | 0.013263 | 0.003149 | 0.339 | 0.718 | 5.8% |
| 40 | 0.007799 | 0.010201 | 0.002677 | 0.098 | 0.980 | 8.1% |

The larger windows show a stronger contribution from transport in
the direction of the measured change. The pressure projection has
magnitude below 0.00014. For R = 40 cells (244.14 comoving kpc/h),
the residual projection is −0.079. With the alternate gravity
interpolation the residual norm falls from 8.1% to 7.0% of |ΔD|.
The initial contrast persists and increases. The ΛCDM gas dominates
the moment at both epochs. The two runs also differ in their initial
fields and expansion histories. These are pre-stellar flows.

## Matched baryon controls

We now use D = j(QUMOND) − j(Newtonian baryons) with the same
initial gas in each pair. The two sites use different registered
centres. The change column again gives |ΔD| in kpc km/s. Each
percentage gives the residual norm divided by |ΔD|. The alternate
columns change one part of the estimate at a time.

| Site | R | Change | Primary | Fourth order flux | Alternate gravity |
|---|---:|---:|---:|---:|---:|
| l_PP | 16 | 3.290e−10 | 115.9% | 127.2% | 115.5% |
| l_PP | 32 | 4.570e−10 | 124.1% | 126.4% | 122.5% |
| l_PP | 40 | 7.614e−10 | 79.3% | 80.1% | 77.7% |
| [q_PP](../peak_spin_budget_1794101/report.txt) | 16 | 1.849e−10 | 25.2% | 5.6% | 23.6% |
| q_PP | 32 | 8.473e−10 | 6.9% | 6.3% | 4.0% |
| q_PP | 40 | 1.446e−9 | 7.4% | 7.2% | 4.4% |

The two endpoints do not resolve the cause of the small baryonic
response at l_PP. In particular, substituting fourth order flux
derivatives or changing the gravity interpolation leaves a large
residual there. At q_PP the two larger spheres show better agreement.
The smallest sphere depends strongly on the spatial estimate. These
results give no universal conversion between an early change of gas
angular momentum and a gravitational torque. For a direct conservation
test one would need the integrated face fluxes and gravity impulses
over the same timesteps. Neither site has a measured disc rotation
curve at these epochs.

Job 1794113 requires successful completion of ΛCDM job 1790654 for
the three-model comparison at q_PP. The two completed analyses
used revision f21a21f3. The compact manifests cover the archived
results. The input manifests refer to the original Grammar directories.
