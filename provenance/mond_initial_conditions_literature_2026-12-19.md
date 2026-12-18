# MOND initial conditions: literature and scope of the current test

[Candlish (2016), MNRAS 460, 2571](https://doi.org/10.1093/mnras/stw1130)
distinguishes a fully relativistic perturbation calculation and consistent
displacement and velocity evolution from the effective backgrounds and
standard early-time assumptions used in practical MOND simulations. Its
cosmological velocity study already compares MOND and ΛCDM. Therefore an
early velocity difference alone is neither a new MOND prediction nor an
observational discriminator without a physically specified cosmology.

[Russell et al. (2026), MNRAS 547, stag399](https://academic.oup.com/mnras/article/547/3/stag399/8497452)
study collisionless νHDM and comparison models in 800 Mpc/h boxes, starting
at z=199 with CAMB/MUSIC inputs and the same seed. They use an approximately
11 eV sterile-neutrino component for νHDM. This is a different matter model
and scale from our baryon-only hydro control, not a validation or direct
exclusion of it. Their assumption that early MOND corrections are suppressed
is model and scale dependent. It must not be applied to the present z=99
zoom without checking its Newtonian peculiar-acceleration distribution and
the actual interpolation function and external field.

Russell et al. also discuss signed transfer functions and using their
magnitude for a MUSIC input. An auto-power spectrum is insensitive to the
sign of a real transfer, but a change of sign matters for the cross spectrum
and relative phase of density and velocity or of different fluids. A common
random seed does not by itself prove that these relations are reproduced.
For this project, preserve the signs and conventions of each transfer through
the generator and compare signed cross-correlations, with a common Fourier
realization and the same gauge and units. Existing project checks include
`results/peak_block_transfer_1779649/README.md` and
`results/peak_seed_force_modes_1780986/README.md`; neither establishes a
relativistically derived QUMOND or BIMOND growing mode.

The current four-way QUMOND/Newtonian velocity swap intentionally separates
initial velocity sensitivity from the force law at fixed baryonic density.
It breaks the original density–velocity transfer relationship and is not an
alternative cosmological initial condition. A complete comparison additionally
needs validated model-specific transfers, the chosen expansion and matter
content, matched phases, and successful hydro and resolution gates. Report a
model that fails to form a matched galaxy rather than forcing a match.
