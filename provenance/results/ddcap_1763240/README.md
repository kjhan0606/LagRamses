# DDO 154 synthetic core fits with finite energy budgets

Grammar 1763240 at ebe5a260. Retain the [six disc fields](../ddjointmass_1763220/README.md), the [widest parameter bounds](../ddwide_1763231/README.md) and the same seven-radius RMS objective in log squared speed. Minimize this objective subject to a ceiling of 1, 3, 5, 10 or 20 percent of 10⁴⁹ erg per solar mass formed, assuming 40 percent return. The ceilings are illustrative. Each fit has its own halo mass, concentration, exponent and core radius. The endpoint work assumes the original static disc and equal virial surface terms.

The [solver](../../tools/ddcap.py) deposits shell masses on 4097 logarithmically spaced radii. Interchanging shell and radial integrals gives a cumulative baryonic mass term multiplied by the enclosed dark mass deficit divided by squared radius. Use the midpoint of the cumulative mass jump at each node. Add the local shell and self-gravity terms. Compare against the [original quadrature](../../tools/ddwork.py) at all 48 earlier fits and independently integrate the work of every selected solution. Require relative agreement within 0.0002, reserve 0.0003 of each ceiling as numerical margin and check the final energy meets the ceiling.

Start SLSQP from the original and wide fits, six seeded random positions and, after the first budget, the preceding solution. Record converged feasible starts and those within 10⁻⁷ of the best mean squared difference in ten times log squared speed. Require a nonincreasing objective as budgets rise and agreement with the unconstrained objective at 20 percent. This gives feasible examples without proving global optimality.

## Speed RMS in the seven fitted rings (km/s)

| Height (kpc) | Mass | 1% | 3% | 5% | 10% | 20% |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0.20 | SPARC | 1.987 | 1.129 | 0.865 | 0.689 | 0.680 |
| 0.20 | KINGFISH | 3.402 | 2.500 | 2.098 | 1.698 | 1.594 |
| 0.20 | Zhang | 3.818 | 2.961 | 2.540 | 2.085 | 1.932 |
| 0.65 | SPARC | 1.435 | 0.704 | 0.582 | 0.496 | 0.485 |
| 0.65 | KINGFISH | 2.831 | 1.935 | 1.542 | 1.154 | 1.048 |
| 0.65 | Zhang | 3.251 | 2.392 | 1.978 | 1.534 | 1.378 |

All starts agree in objective within the stated tolerance. The [fits](caps.csv) show that at 5 percent the three outer radii give RMS differences of 2.09–7.45 km/s. The [residuals](residuals.csv) are synthetic. Recovery with observational errors and the occurrence rate of these halos in cosmological simulations are separate questions.

Verify with `sha256sum -c artifacts.sha256`.
