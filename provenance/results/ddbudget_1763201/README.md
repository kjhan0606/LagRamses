# DDO 154 stellar energy supply at fixed halo endpoints

Grammar 1763201 at 5d3ee372. The [script](../../tools/ddbudget.py) keeps the eight [initial and final halo pairs](../ddwork_1762752/README.md) fixed. Hold the stellar profile shape fixed and scale its external energy term linearly with present stellar mass. The reference supernova energy is 10⁴⁹ erg per solar mass formed. Use zero or 40 percent mass return. The [table](budget.csv) also solves for the present mass at which the requirement equals an illustrative 5 percent of that budget. Five percent is a sensitivity marker with no exclusion authority.

[Hunt et al., Table B.2](https://www.aanda.org/articles/aa/pdf/2019/01/aa34212-18.pdf#page=43) give DDO 154 log stellar mass 7.156 and log star formation rates −2.097 and −2.562 in solar units per year for the FUV and Hα based columns. Scale all three by (4.04/4.30)² in linear units. This gives 1.264 × 10⁷ solar masses and rates of 0.00706 and 0.00242 solar masses per year. The table also uses the [SPARC and rounded Zhang estimates](../ddo154_photometric_halo_20261203/README.md). Stellar population assumptions differ. The estimates provide alternative normalizations and carry no independent statistical weights.

For the original 4.085 kpc core at 0.65 kpc gas height the required fractions with 40 percent return are 3.64 percent (SPARC), 7.49 percent (KINGFISH) and 9.47 percent (rounded Zhang). The illustrative 5 percent crossing occurs at 1.909 × 10⁷ solar masses. For KINGFISH, even complete transfer of the reference energy would require 223 or 652 Myr of star formation at the two constant rates. These equivalent durations ignore stellar lifetimes and cannot reconstruct earlier bursts. The 2.915 kpc alternative at the same gas height needs only 3.02 percent with KINGFISH mass. No fitted halo is thereby ruled out.

Changing the stellar mass generally changes both the QUMOND target and the allowed halo family. The [joint recomputation](../../tools/ddjointmass.py) addresses this dependence separately. No measured rotation speeds enter here.

Verify with `sha256sum -c artifacts.sha256 parents.sha256`.
