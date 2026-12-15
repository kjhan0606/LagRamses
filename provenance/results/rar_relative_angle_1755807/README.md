# Relative stellar and gas orientation at fixed ring-mean Newtonian acceleration

Grammar 1755807 at 5159627 uses [DDO 133](../ddo133_maps_1753106/README.md) at the P3 centre, PA 0 and cut stellar profile, and [DDO 168](../ddo168_field_1755705/README.md) at 46.5 degrees and the IRAC centre. Natural and robust H I weightings are separate versions of each galaxy. The 32 kpc periodic cube has 256 cells per side. We retain all sampled radii above 1 kpc. Source baselines are the archived unrotated reference fields.

Quarter turns are array permutations in the disc plane. They preserve gas mass on every discrete shell and keep the 64 ray set invariant. Linearity and grid symmetry therefore preserve the ring mean of inward Newtonian acceleration. Adding the unchanged spherical NFW term preserves this equality. The code checks both identities. Local forces and the baryonic centre of mass may move. The QUMOND solver recomputes the nonlinear phantom source and second Poisson solution in each case. Rotating both components together tests the entire chain.

Across all reported rings the Newtonian relative change is below 7e-16 and the joint-turn QUMOND change below 4e-16 dex. Gas-only quarter turns yield small nonzero changes. Over all three turns the maximum circular-equivalent speed changes are 0.0722 km/s in DDO 133 and 0.2090 km/s in DDO 168. No synthetic orientation is a separate observation or a dynamical equilibrium model. Quarter-turn samples alone cannot identify an individual angular harmonic.

[Summary](products/summary.csv) · [Ring-level accelerations and speed changes](products/rings.csv)
