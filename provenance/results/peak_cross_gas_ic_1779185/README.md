# QUMOND control with LCDM baryon perturbations

Grammar 1779185 used revision 8abe2d5d to copy the L8–L14 baryon
density contrast and three velocity components from LCDM 1776871.
All 28 GRAFIC field payloads, including plane record markers, match
the originals by SHA256. The geometry, initial scale factor, Hubble
parameter and baryon fraction match between the two headers. Only
the matter and vacuum density parameters change. The new files use
the baryon-only header of QUMOND 1776625. The original inputs stay
unchanged. The QUMOND passive fields and masks are linked separately.
No CDM particle files are present.

Both models start at z = 99. For equal starting scale factors dfact
is unity and the vfact ratio reduces to a/H0 in the GRAFIC reader.
Thus the shared input velocities do not require a growth-rate
rescaling. The density conversion includes the model's own Ωb/Ωm.
The [dual mask check](../../tools/peak_dual_mask.py) reproduced the
LCDM refinement mask and counted 30,114,000 marked L14 cells. This
number is not a particle count within a halo.

The preparation wrote about 1.5 GiB under
/gpfs/kjhan/RAR_QUMOND/analysis/peak_cross_gas_ic_1779185.
Grammar 1779192 uses build 1776473 and the unchanged one-step
QUMOND deck of 1776485. Its sole purpose is a no-dump reader and
initial evolution test. It requires the same mesh coverage and
cosmological time as the original baryon-only step. Force and energy
are allowed to change with the new source. The run checks both
Poisson residuals and the thermal and tracer inventories.

This deliberately changes the initial perturbations while fixing
the QUMOND background and solver. It does not provide a relativistic
MOND transfer function. The LCDM run contains live CDM, a different
background and a different refinement scheme. Isolating the force
law requires the corresponding Newtonian gas control on the same
mesh. A first-step receipt alone cannot measure local force convergence.
