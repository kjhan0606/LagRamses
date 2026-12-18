# The disparity in local Newtonian gas forces precedes zoom evolution

Grammar 1779165 used revision 640f7ca1. We read the original L14 GRAFIC
baryon contrasts at z = 99. The two models use common noise seeds but
different transfer functions. Q uses a phenomenological baryon-only
GR seed. Both estimates below use Newtonian gravity on the gas alone.

We use the [same spherical kernel](../peak_gas_window_1778844/), 343
comoving sites, and the same 1458 pc outer radius as the
[matched comparison](../peak_matched_budget_1779161/). We assign the
early snapshot scale a = 0.01007596192292711 to both the raw input
grid and the evolved grid. All radii in pc refer to this common scale.
Multiplying the input contrast by the mean baryonic source coefficient
uses Ωb. The density in the evolved files is already in units of the
total mean density and uses Ωm. The common conversion isolates changes
in the density pattern from the explicit scale dependence of the force.
The initial entries therefore describe the seed at the comparison
scale, not physical acceleration measurements at z = 99.

| Radius (pc) | Initial Q gas / LCDM gas | Evolved Q gas / LCDM gas | Q field change | LCDM field change |
|---:|---:|---:|---:|---:|
| 365 | 4.221e−5 | 4.213e−5 | 0.774% | 1.681% |
| 729 | 4.969e−5 | 4.958e−5 | 0.774% | 1.477% |
| 1000 | 5.598e−5 | 5.584e−5 | 0.774% | 1.399% |

The ratios compare vector rms values. Field changes compare the norm
of the vector difference to the initial norm. Every evolved ratio
reproduces the matched budget to relative tolerance 1e−12. At 729 pc,
the initial gas contrast already gives a factor of about 20000 in
the compensated force. These windows suppress smooth large-scale
fields. The [gas monopole](../peak_initial_gas_match_1777820/) probes a
different quantity. Neither statistic measures the total gas mass
ratio or the rotation speed. To isolate a force law, use the same
source field. To compare cosmologies, propagate the initial disparity
through the evolution and report it explicitly.
