# Astra 6.3 review of a finite-volume vertical gravity observable

The PRL draft tests excess restoring acceleration divided by height against a geometric inequality for nonnegative aligned ellipsoid mixtures. The independent Milky Way forecast does not have a robust positive prediction across baryonic models. The review proposes an integrated observable for development using only previously analysed DDO 154 equilibrium models. No new target values are opened.

For positive heights and downward-positive restoring acceleration, the vertical momentum equation is

    ∂t(ρ u_z) + ∇·T_z = −ρ g_tot + S_z,

where T_z contains all advective and stress fluxes of vertical momentum and S_z denotes additional momentum sources. Integrating over a finite window gives

    Kweighted = [−∂t ∫ρ u_z dV − ∮T_z·n dA + ∫S_z dV − ∫ρ g_bar,N dV] / ∫ρ z dV.

The quotient averages K by nonnegative ρz weights. Apply the geometric order to the full supports and average independently normalized sectors with the same azimuth weights to preserve the theorem. For a steady hydrostatic gas with zero side stress, mean vertical streaming and source terms, the surface term reduces to the lower-minus-upper vertical pressure integral. This formulation replaces estimation of local vertical pressure gradients by pressure-boundary differences. It does not make deprojection, stress, or baryon subtraction error disappear.

Astra highlighted a stronger identifiability limitation than exact edge-on foreshortening. For a flat disc with a local Gaussian velocity distribution, hold density and mean velocity fixed and change the diagonal velocity covariance by (−δ cot²i, −δ cot²i, δ) in radial, azimuthal and vertical coordinates at inclination i. The line-of-sight quadratic form of this change vanishes at every azimuth, so the local Gaussian line profile, the optically thin cube and its linear beam/channel convolutions are identical while the vertical stress changes. Positive definiteness constrains the change. This establishes a degeneracy of vertical inference, conditional on fixed horizontal mean motion and absent an independent radial dynamical closure. The in-plane pressure also changes for i≠90 degrees, so the construction is not a proof that both alternatives satisfy full stationary galaxy dynamics.

The review recommends evaluating the finite-window pressure recovery and the LOS-invariant covariance shift in the two existing 256-cubed NFW and QUMOND equilibrium octants. The NFW reference uses the original analytic spherical halo, avoiding image effects in the later periodic-halo live initial-condition version. Only the 256-cubed run saved density and pressure arrays. Compare quadrature on the same mesh and disclose that a mesh convergence check is still absent. Use one developmental pair of windows fixed in the analysis code, check the prescribed q0=0.20 support bound, reconstruct fields from the exact archived baryonic inputs and measure the relative amplitudes needed to erase or create the contrast. Independent observations, anisotropy and nonthermal stress constraints, disequilibrium, projection geometry and nuisance calibration remain necessary for a gravitational exclusion.
