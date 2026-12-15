# Allowing different gas damping in the two gravity models

Grammar 1757991 at b4e46de5 reads the [72 gas histories](../ngc1744_damping_1757954/README.md). The [selection code](../../tools/ngc1744_damping.py) first reproduces the original paired-damping selections and omitted-ring tables byte for byte. It then fits each gravity model independently for damping, pattern speed and age within each of the same four stellar reconstructions. That gives 162 density templates per law per map. The damping rate equals d times the equilibrium angular frequency. The grid includes d = 0, 0.5 and 1. Selection uses only the H I density quadrupole. All velocity values come from simulated gas with evolved tracer weights.

The omitted-ring test repeats the selection and the C1 trend match on five radii, then evaluates the sixth. The two sensitivity minima use all pairs with density RMS within 10 or 25 percent of each law's optimum. The tolerances carry no observational probability. Each map uses the same six H I rings. Even an omitted ring contributes to the underlying gravitational field.

## Results

All four maps select speed 10 km/s/kpc and 60 Myr for QUMOND versus 100 Myr for NFW. NFW always selects d = 0. QUMOND selects d = 0.5 for B and zero otherwise. The prevalence of the lower edge prevents interpreting this as a measured damping rate. Numerical dissipation persists in all cases.

| Stellar case | Third gap | Omitted third | Omitted C1 shape | Minimum within 10% | Minimum within 25% |
|---|---:|---:|---:|---:|---:|
| A | 1.193 | 1.095 | 0.220 | 0.775 | 0.635 |
| B | 1.270 | 1.321 | 0.363 | 0.979 | 0.839 |
| C | 1.226 | 1.218 | 0.265 | 0.795 | 0.686 |
| D | 1.226 | 1.218 | 0.265 | 0.795 | 0.686 |

All gaps are LOS RMS in km/s. The omitted density error favors QUMOND for A and B and NFW for C and D. Thus a third harmonic difference survives this particular uncertainty in the motion, while the density results do not consistently rank the laws. Testing numerical dissipation requires refinement at zero explicit drag. The calculations share one galaxy and a prescribed gravitational field. They cannot establish detection of the modeled signal in observed velocities.

[Results](products/selected.csv) · [Omitted radii](products/folds.csv)
