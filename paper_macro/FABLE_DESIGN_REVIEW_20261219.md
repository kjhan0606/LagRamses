# Fable design review, 2026-12-19 — verdict: APPROVE WITH CHANGES
(Full text returned to the driver session; key points recorded here.)

Q-GOAL: option C usable and consistent but implements Eq. (5) only, not Eq. (6). Eq. (6) is the pairwise collision
integral on two shifted Maxwellians; pairwise MC sampling the same dsigma reproduces the same mean drag. The paper's
"factor ~10" compares with a constant sigma evaluated at v_cir (reproduced: sigma_T(v_cir)/sigma0=0.386 vs Eq.5 0.096 at
w=v_cir=40 km/s), NOT with per-pair sigma(v_rel) sampling, which lagRamses already does.
Q-LEAN: three tests fine; test 2 -> two-stream small-drift decay vs Eq. (6) with sigma_eff; Kn as log-bin histogram +
min/max + mass fraction Kn<1 at coarse steps (median not reducible); drop sidm_macro_kn_max.

Findings: (1) central problem correct; paper internally inconsistent (small-drift truncation yet <u^2>=3 v1D^2);
Eq. (6) purely dissipative; energy-conserving N-body form = Fischer et al. 2021 frequent-scattering scheme, equivalent in
the mean to C with isotropic scattering. Eq. (6) exponent is beta^(-1/2), not beta^(1/2) (check PDF).
(2) Eq. (5): v*^5 exp(-v*^2/2), normalisation 8, momentum-transfer weight (1-cos); equals Yang&Yu viscosity sigma_eff for
cross sections depending on v^2(1-cos) (incl. Eq. 2); differs otherwise. sigma_eff is a transfer cross section -> force
isotropic sampling. Code 'yukawa' rate sigma0/(1+(v/v0)^2)^2 (sidm_scatter.f90:931) is neither Born total nor sigma_T of
Eq. (2), while the angular sampler matches Eq. (2) with w=sidm_v0 (:1130): build the table from an explicit dsigma.
(3) No Kn switch; beta at oct level with N-1, require N>~30 (sidm_npart_min default 2 gives 50% bias); Yukawa
dln sigma_eff/dln v1D = -2.3..-3.5. (4) conservation unchanged; subcycle/guard abort unless constant -> extend to per-cell
sigma_eff (guard: table max); cap power_law at low v1D; per-thread accumulators for the Kn histogram.

Required changes: relabel as "sigma_eff (Eq. 5) closure"; isotropic sampling in macro_eff; table from explicit dsigma
(Eq. 2, w=sidm_v0) and document the yukawa-rate mismatch; oct-level beta, N-1, minimum count, no Kn switch; extend
subcycle/guard to per-cell sigma_eff; fix beta exponent; drift-decay test.
