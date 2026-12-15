# DDO 47 spherical halo approximation bounds

Grammar 1756560 at fb60ad74 reads the [map-only targets](../ddo47_outer_1756508/README.md). It replays the [earlier NFW trial norms](../ddo47_halo_1756536/README.md) and checks the Burkert enclosed mass integral against direct quadrature. No observed rotation data were used.

## Shape constraints

At each radius let q denote the QUMOND circular equivalent and b the squared Newtonian baryon speed. For projected tolerance e a common spherical halo mass M must satisfy the intersection across maps of

    max(0, max(0, q − e/sin i)^2 − b) r/G ≤ M ≤ ((q + e/sin i)^2 − b) r/G.

Consider nonnegative density rho with r^(3−p) rho nonincreasing over the whole interior. M is then nondecreasing and concave in r^p because dM/d(r^p) = (4 pi/p) r^(3−p) rho. For p=2 this class contains NFW. For p=3 it includes all nonincreasing densities, including finite cores. These assumptions refer to the full range from the origin to the final radius. An inner cusp alone does not imply the p=2 condition.

The least nondecreasing concave majorant of the lower bounds, anchored at zero, must lie below every upper bound. Linear interpolation in r^p gives a constructive density on shells when feasible. Binary search returns the smallest feasible peak error. Independent linear programs check feasibility 1e-5 km/s above and infeasibility the same distance below each positive threshold exceeding that numerical tolerance. The [witness table](products/witness.csv) stores enclosed masses and slopes in units of 1e9 solar masses per unit of normalized (r/r_last)^p. No equilibrium distribution function or cosmological abundance constraint is imposed.

## Parametric trials

Each grid has 201 mass offsets from −0.8 through +1.2 dex. NFW samples 241 concentration offsets within ±0.6 dex. Burkert samples 241 core radii from 10^(−0.5) to 10^1.5 kpc. Both use the same dark fraction and virial normalization. These broad intervals test flexibility without population weights. Peak minimizes the largest absolute projected residual across maps and radii. Norm minimizes the larger of the two seven- or five-ring Euclidean norms. Each is in km/s. Grid shape, edge and bend columns refer to the norm optimum only.

For the seven outer radii at 37.4 degrees, M/L 1 and 512³, the p=2 and p=3 floors are 1.817 and 0.350 km/s. The expanded NFW norm is 3.392 km/s at +1.19 dex in mass, close to the boundary. Other cases hit the boundary. The Burkert norm falls to 0.923 km/s. The [summary](products/summary.csv) contains all 24 configurations. Treat grid minima as feasible examples, not global lower bounds.
