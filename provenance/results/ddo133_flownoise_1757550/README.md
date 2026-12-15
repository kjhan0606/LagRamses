# Noisy synthetic spectra for the nominal DDO 133 halos

Grammar 1757550 at 7ff60b37 replays the [refined tracer evolution](../ddo133_beamflow_1757419/README.md). All 120 original clean arrays agree to absolute tolerance 1e-10. The conservation and integration audit matches byte for byte. The 24 physical tracks combine two assumed centres, four gas gravity maps and three prescribed gravity fields. The halo alternatives are the nominal stellar-mass assigned NFW and DC14 profiles.

At 30, 60 and 90 Myr the code adds four sets of 36 displaced off-source noise spectra to each beam-mixed signal before the seven-coefficient fit. The noise sampler uses only the four outer 320 by 320 pixel squares. The galaxy's measured line velocities stay withheld. At 60 Myr the robust gravity-map QUMOND trials reproduce a separate single-placement fit for the first noise placement in each beam and centre. The archive contains 144 blocks of 144 placements, six radii and seven coefficients. Its keys specify centre, gravity map, law, beam and age.

The same noise patches are reused across models and conditions. Adjacent placements overlap and both maps come from the same observations. They are unsuitable for independent-trial error bars. A residual against a competing model should use noise on the simulated observation only. Pairing two noisy curves can spuriously cancel the noise.

[Recovered coefficients](products/noisy.npz) · [Integration checks](products/audit.csv)
