# Cause of the drift-decay offset (2026-12-19)

Two-stream drift test (U=0.3, unit v1D, rho=1, t in [0,1]). The reference
Gamma_1 = 8/(3 sqrt(pi)) rho sigma_eff v1D is the first-order Chapman-Enskog
(Maxwellian-ansatz) rate. It is exact only for Maxwell molecules (sigma v = const).
For other laws the stream distributions distort after a few collisions and the
decay slows. The first-order rate is an upper bound (variational principle).

| case | lagRamses kernel | independent DSMC (no lagRamses code) |
|---|---|---|
| Maxwell molecules | 0.996 +- 0.005 (64 seeds) | 1.005 +- 0.007 (16 x 400k) |
| constant sigma | 0.9909 +- 0.0033 (256 seeds) | 0.9906 +- 0.0012 (640 x 400k) |
| Born Yukawa, Born angles (v1D=v0) | 0.975 +- 0.007, 0.965 +- 0.006 (dt/2) | 0.9697 +- 0.0016 (320 x 400k) |

Ratios are Gamma_fit / Gamma_1(finite U). Windowed rates start at 1.004 (exact
Maxwellian initial state) and fall later, as expected. The kernel agrees with the
independent solver in every case. The offset is kinetic theory, not a code bias.
The macro_eff closure uses a velocity-independent sigma per oct and therefore
behaves like the constant case (1.004 relative). Eq. (5) itself is first order.

Scripts: drift_cause/ (independent DSMC: Bird NTC, one global cell, disjoint pairs).

## Test after switching to direct references (128 seeds, nout=50)

| case | Gamma_fit | reference | ratio | dev |
|---|---|---|---|---|
| maxwell | 0.5005 +- 0.0023 | 0.5 (exact) | 1.0009 | +0.19 sigma |
| constant | 1.4883 +- 0.0066 | 1.4904 +- 0.0018 (DSMC) | 0.9986 | -0.30 sigma |
| born_pairs | 1.4472 +- 0.0069 | 1.4419 +- 0.0024 (DSMC) | 1.0037 | +0.73 sigma |
| macro_eff | 1.4803 +- 0.0070 | 1.4763 +- 0.0018 (DSMC x sigma_oct) | 1.0027 | +0.55 sigma |

drift decay: PASS. The constant reference comes from indep_dsmc_640.py
(indep_dsmc_big.py with 640 seeds, gmax=12); Born from indep_born.py.
