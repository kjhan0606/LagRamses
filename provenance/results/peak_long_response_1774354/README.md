# Effect of longer waves on a fixed initial perturbation

Grammar 1774354 drew eight independent Gaussian fields in a periodic
1600 Mpc/h cube at z = 99. The two cosmologies use common phases.
The baryon-only input uses a GR transfer and a Lambda-like background.
The LCDM source uses total matter. We limited the input to integer
Fourier radii 1 through 112. The same short modes (radii 16 through
112) and positions appear at every cutoff. The longest admitted
wavelength varies within the same cube. It is not the box size.

Selection used only the short baryon density modes in the Q input.
After Gaussian smoothing with comoving width 6.25 Mpc/h, we selected
local maxima above or equal to twice the rms in each realization.
At every peak we took half the difference of the signed inward force
components at offsets of ±6.25 Mpc/h and averaged over three axes.
Positive values indicate compression in this statistic. Negative values
do not determine the subsequent fate of the gas.

Let S be the short input and L the longer modes admitted at a given
cutoff. F is the differential acceleration above, in units of a0. We
solved the Newtonian Poisson equation, applied the simple interpolation
function to its vector field and projected the resulting flux onto
longitudinal modes. The difference F(S+L) − F(L) measures the response
to S in that environment. We compared this with F(S). In the Newtonian
gas control we checked additivity directly. For LCDM an independent
finite-separation Fourier kernel reproduced the signed inward forces.

All eight draws used a 256³ grid. The first also used 512³ with identical
modes, sites and physical separations. The arrays remain on Grammar
in /gpfs/kjhan/RAR_QUMOND/analysis/peak_long_response_1774354/forces.npz.
The full manifests were verified there. These initial fields do not
test later AMR evolution, galaxy formation, rotation curves or the RAR.
The largest modes require a relativistic prescription for a physical
interpretation. Peaks in the same draw share the long-wave field.

