# Particle sampling error on two radial force contrasts

Grammar 1764374 at 9fa82d79 injected each fine-grid [20 percent cap fit](../tcap3351_1764364/README.md) into three disjoint NFW shells. The sampler draws NFW radii and isotropic directions then flips each direction with probability (1−δ)/2 for its odd fractional density perturbation δ. This produces the prescribed density because δ reverses under inversion. We use 256 independent realizations with 2048 particles per shell at each of two stellar normalizations and two molecular masks.

The [check](checks.csv) compares the RMS of the reconstructed angular force error to the independent particle expectation. For a complex coefficient a the variance is (4/E[w² sin^(2m)theta] − |a|²)/N. Odd density perturbations leave the even second moment unchanged. Each shell contributes independently through its squared radial response. Parseval averaging over azimuth and the two normalized contrasts gives a factor 1/4 on summed complex power. The measured RMS is 0.983–1.027 of prediction. Acceleration units are 1e-10 m/s².

[Predictions](noise.csv) use the [smooth NFW counts](../tparent3351_1764368/README.md). With the same 25 Mpc/h box they imply these ranges across four injected fields.

| IC level | Noise / original joint difference | Noise / remaining difference after fit |
|---|---|---|
| 11 | 53.2–56.3% | 92.9–108.0% |
| 12 | 18.8–19.9% | 32.8–38.2% |
| 13 | 6.7–7.0% | 11.6–13.5% |
| 14 | 2.4–2.5% | 4.1–4.8% |

This measures density projection error through m=25 in an assumed basis with fixed centre and orientation. It excludes unresolved modes, correlated particle structure, force discretization, baryonic response and observational uncertainty. IC mass level and AMR spatial refinement must be tested separately. The estimates do not establish an actual zoom requirement for other galaxies or any evidence of modified gravity.

Verify with `sha256sum -c artifacts.sha256`.
