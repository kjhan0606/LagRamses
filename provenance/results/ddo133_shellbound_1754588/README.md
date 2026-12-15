# How closely can spherical matter reproduce the DDO 133 mean radial force?

Grammar 1754588 used 1241cb7. We keep the same baryon map in the two fields. At each radius we express the azimuthal mean inward force as an equivalent circular speed. The target is the QUMOND field solution. The comparison adds a freely chosen spherical mass profile to Newtonian baryons. Neither field uses observed velocities.

## Construction and checks

Write x = r³, m = GM(<r), b = r g_bar and v = sqrt(r g_Q). Use kpc and km/s consistently. A speed tolerance e gives bounds

    r [max(v − e, 0)² − b] ≤ m ≤ r [(v + e)² − b].

For nonnegative density, take the cumulative maximum of the lower bounds including zero at the origin. This gives the smallest possible nondecreasing m. For density nonincreasing with radius we also need concavity in x, since the slope between knots equals 4πG/3 times the mean shell density. Replace the cumulative maximum by its least concave majorant. If this exceeds any upper bound no admissible solution exists. Otherwise its piecewise linear interpolation supplies a constant density in each shell. No outer mass, smoothness, cosmological abundance or distribution function constraint is imposed.

Bisection finds the minimum maximum absolute speed error. The [profiles](products/witness.csv) give one solution for each orientation and radial selection. The density proxy is Δm/Δx. The code checks the reconstructed velocities, verifies synthetic rising and falling profiles and independently checks feasibility with linear programming in shell densities at ±0.00001 km/s from positive optima for the nine views. At zero the nonnegative lower limit is automatic. The bend column in [bounds](products/bounds.csv) evaluates that speed solution. It need not be the minimum bend discrepancy.

## Results

The broad selection covers ten rings at 66–165 arcsec. The outer selection covers six rings at 110–165 arcsec. Each selection is fit separately. The mass-grid rows (view −1) include two centres, two position angles, three M/L values, two H I reductions, two stellar extents and three meshes. Nine additional P3 views use the [remapped fields](../ddo133_maprar_1754558/) at M/L = 0.3. The reference case overlaps the mass grid. These counts are sensitivity checks on one galaxy.

* Nonnegative shells reproduce all sampled mean speeds and hence all sampled bends exactly for every input.
* Even with nonincreasing density, the outer selection admits exact agreement for every input. The broad selection has a 0.371–0.487 km/s floor across the nine P3 views. At the reference view this is 0.415 km/s. The exhibited solution has a maximum bend discrepancy of 0.0230 dex.
* Among 48 fine-mesh mass inputs, 22 admit exact agreement on the broad selection with nonincreasing density. Moving the reference centre to Iorio lowers the floor to 0.00423 km/s. Changing that map to natural weighting gives zero.

These are conditional bounds for the sampled force monopole. They cannot establish that a cosmological halo has the fitted profile. A residual relative to a particular NFW or DC14 assignment cannot by itself distinguish QUMOND from all spherical mass distributions. Nonaxisymmetric velocities offer a separate test.
