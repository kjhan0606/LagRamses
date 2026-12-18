# Signed forces and conditional predictions for two DR2 candidates

Job 1773345 stopped at the first nonpositive radial force. Job 1773349
computes the signed mid-plane acceleration directly. A positive value
points inward. The four numerical setups vary mesh, domain and vertical
structure as for the DR1 pilot. The sampled QUMOND force is outward at
0.5 and 1.5 beams in J125956-192430 for both stellar priors in all four
setups. The paired speed calculation uses only radii where QUMOND permits
a circular orbit. The full signed table preserves the two excluded radii
per prior. A blank paired speed does not rule out a circular orbit in NFW.

Grammar 1773361 checked the Newtonian component independently with the
azimuth-integrated Newton kernel of an isolated exponential vertical disc.
Direct angular integration checked the kernel. Half-beam quadrature panels
split at the radial singularity and taper breaks. All 28 combinations of
seven H I profiles, two stellar priors and two paired thickness and taper
choices yielded outward Newtonian acceleration at each inner radius.
The maximum 48-to-96 point change was below 4e-22 m/s². This tests the
assumed surface profiles. The H I variants share the same detection mask,
the stars remain fixed within each prior, and the calculation does not
validate the QUMOND boundary condition or exclude unresolved central mass.

The pilot NFW model assigns halo mass statistically using aperture stellar
mass. It assumes an unstripped halo even for the possible satellite
J130235-113803. Both distances use a CMB-frame flow model with 300 km/s
dispersion. The 4096 draws omit external fields, gas pressure, beam
smearing, correlated photometric errors and uncertainties in geometry.
No resolved observed velocity was used. Full draws remain on Grammar.
