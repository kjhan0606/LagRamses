# DDO 154 energy scale for rearranging a spherical halo

Grammar 1762752 at 9ae4d451. For each nonzero core in the [synthetic fits](../ddimit_1762729/README.md), compare to the NFW parent with the very same mass and concentration. The fixed [baryonic profiles](../ddo154_fixed_source_inputs_20261202/README.md) are common to all fits except for the stated vertical gas scale height. The two light anchors change the halo prior only.

## Calculation

Assume virial equilibrium at both endpoints, a spherical dark component, equal outer mass at R200 and no change in the surface-pressure term. Write D = M_initial − M_final for enclosed dark masses. The change in the halo's self energy after virialization is G/4 times the integral of D(M_initial + M_final)/r² from zero to R200. The [code](../../tools/ddwork.py) checks this against the difference of the direct binding integrals divided by two.

For a static external baryonic potential Φ, include the change in the halo integral of Φ + r Φ′/2 against dark mass. Only the spherical average enters for a spherical halo. An external shell dm at radius s inside R200 contributes

    (G dm / 2) [D(s)/s + integral from s to R200 of D(r)/r² dr].

This follows by integration by parts using D = 0 at the outer boundary. Exterior shells contribute zero. Integrate the tabulated surface densities on each linear segment and the vertical exponentials using Gauss–Legendre and Gauss–Laguerre quadrature respectively. Check the masses against the source contract. Double both quadrature orders and the radial sample count, requiring less than 0.1 percent change in every contribution.

## Reference budget

Follow the [DDO 47 diagnostic](../../tools/ddo47_energy.py) with 10⁴⁹ erg per solar mass formed. The [summary](summary.csv) uses the same present-day 2.65 × 10⁷ solar masses for every disc. The first ratio assumes zero mass return and the second uses 40 percent return, increasing formed mass by 1/0.6. Neither is an integrated prediction of the channel-resolved stellar population implementation used in the [early test](../qumond_popiii_1752604/README.md). Energy in gas is not necessarily transferred to dark matter. The diagnostic excludes cosmological assembly, time-dependent disc gravity, gas losses and AGN work. It estimates endpoint energy differences, without establishing a lower bound for arbitrary assembly histories.

For the closest SPARC-anchored match (0.65 kpc gas height, 4.085 kpc core), the halo self term is 1.281 × 10⁵⁵ erg, the stellar term 5.40 × 10⁵³ erg and the gas term 2.708 × 10⁵⁴ erg. Their sum is 1.606 × 10⁵⁵ erg, or 6.06 percent of the zero-return reference and 3.64 percent with 40 percent return. Across the four flexible-radius fits the corresponding fractions span 2.47–6.06 percent and 1.48–3.64 percent. All component changes under resolution doubling are below 4.6 × 10⁻⁸ in relative units. This checks quadrature alone.

Verify with `sha256sum -c artifacts.sha256`.
