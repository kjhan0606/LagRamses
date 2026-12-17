# Referee report: Paper I (Overleaf c2ab711b)

**Basis.** This rests only on my reading of the supplied LaTeX and four result summaries. I ran no code, opened no archive and verified no citation. Where I say "checked", I mean hand arithmetic on numbers quoted in the text.

## Q-GOAL

Yes in substance, but not yet as written. The defensible contribution is a negative, methodological one, and it does not distinguish ΛCDM from QUMOND in any observed galaxy.

- **Bends carry little of the signal.** Against a fixed, photometrically assigned NFW halo, paired bends retain about 1–2 per cent of the squared shape separation (up to 8.5 per cent under the assumed exponential correlation). The separation sits in the radial slope and normalization.
- **Those coordinates are the nuisance-degenerate ones.** Slope and normalization shift with halo mass and concentration, cores, M/L, pressure support and geometry. Once the halo is free (the NGC 2403 monotone-shell fit, k ≈ 0.004), nothing separates the models.
- **This motivates the long-term programme.** Rotation-curve structure alone cannot decide without independent halo priors, which is the case for the hydro zooms. Those are not needed for this paper.

The body is mostly scrupulous about its limits. The abstract, the status of the masked candidates, and the placement of the mock results are not (findings 1–3).

## Q-LEAN

The paper reads as a lab log. Roughly half can go without hiding any limitation.

**Material problems (must fix):**
- The screening log in §3.10–3.11 (DDO 99/190, the THINGS screen, NGC 3351, NGC 4826, WALLABY, MHONGOOSE, NGC 1672, IC 1954) should become one paragraph and one status table. The IC 1954 predictions and oracle power belong in a frozen protocol appendix or Paper II.
- About 15 paragraphs of new results sit in "Discussion and conclusions" (mocks, control pairs, scalar law, K_z, spheroid fits). Move the mocks to a Results subsection with one table and write a short conclusions section.
- "DC14", "local vector" and "smooth-force control" are never defined.

**Optional cuts:**
- Appendix A and the pressure-interval subsection can become two sentences.
- In NGC 2403, drop the P_correct ≤ 50.7 per cent calculation and the S(u) monotonicity proof, and reduce Appendix B to a sentence.
- Cut the K_z and spheroid-mixture material (no data), or defer it.
- Present the M/L linearization as a table rather than prose.
- Reduce the coreNFW section to one paragraph; Fig. 2 is optional.
- Reduce the radial-flow test to one or two sentences.

No new campaign is required for the claim as I would restate it. Nothing here calls for unmasking any target.

## Recommendation

**Major revision before submission.** The core result is publishable in MNRAS after restructuring and rescoping. In its present form I would expect a referee to return it for length, focus and abstract–evidence mismatch.

## Findings, ranked by severity

**1. Abstract and conclusions overstate or obscure the evidence (Abstract; §3.1; §3.6; Discussion).**
- *Mocks not labelled.* "36 held-out DDO 52 trials" does not say the trials are synthetic cubes at one fixed source geometry, brightness and pressure model.
- *Fractions without absolute distances.* In NGC 7793 the nominal shape distance is itself about 1.4–1.5 on the 12 rings (from the halo-width paragraph and Tables 1–2). The "99 per cent lost" is therefore a loss from a separation that was never decisive. For DDO 154 the answer depends entirely on which error catalogue is used (D_W 2.0–3.6 with the 1989 errors against 0.35–0.62 with Iorio 2017).
- *Fit ranking, not model selection.* "For every positive definite correlation matrix" sounds like a strong result, but it ranks fits to three points. D_shape = 2.18 for QUMOND on two shape degrees of freedom is roughly p ≈ 0.09 under independent Gaussian errors. The published 3.6 μm fluxes span 2.3–4.3 mJy, which is the dominant uncertainty, not a footnote.
- *"Both reductions" overweights the refit.* The refit returns a dispersion of 0.284 km/s at 108″ against a 2.58 km/s channel. That is a degenerate fit, not an independent reduction.
- *NGC 2403 deficit.* The outer deficit is a property of a restricted halo family: ±0.15 and ±0.11 dex, no baryonic response, and a halo assigned from Υ = 0.29 while the disc uses 0.50–0.70. Using the disc mass cuts the minimum deficit from about 19–22 to 7.5–15 km/s. Please also confirm that the adopted stellar-to-halo relation is calibrated at the DDO 52 and DDO 154 masses; I have not checked.
- *Suggested abstract wording:*
  - "In synthetic H I cubes of one fixed DDO 52 source model, 36 held-out noise realizations give a unique QUMOND classification for 6 QUMOND injections and 1 smooth control; the test has little power."
  - "The absolute shape separation between the fixed predictions is itself only D ≈ 1.4 in NGC 7793."
  - "These rankings compare fixed predictions on three rings and do not constitute model selection; published 3.6 μm fluxes differing by a factor 1.8 change the ordering."

**2. Blind status and protocol for the independent candidates are undefined (§3.10–3.11).**
- *Inconsistent exclusion.* NGC 3351 and NGC 4826 are excluded for failing the centre-subtracted 0.05 dex match. IC 1954 has no match at 256³, a match in one geometry at 512³, and a mismatch of 0.078 dex at 83 pc, yet its status is left open. The statistic also changes silently from acceleration-matched pairs in log acceleration to an unpaired linear speed bend.
- *Nothing is frozen.* There is no stated velocity extraction, error model, decision rule or inconclusive outcome for IC 1954.
- *The paper's own numbers say the test is underpowered.* Oracle power is 19–25 per cent at 1 km/s per ring, 90 per cent needs errors below 0.26–0.33 km/s, and the pooled pair gives the 5 per cent floor. I checked the oracle arithmetic and it is correct. This should be stated as "not confirmatory under any realistic H I precision".
- *Ambiguous sentence.* "The feasible pairs bound the worst-case power" should read "give an upper bound on the minimum power".
- *"Blind" claims more than a reader can verify.* Several screened galaxies probably have published rotation curves. Use "velocities not accessed in this analysis" and declare prior exposure.
- *Add one table.* Columns: galaxy; role (development, retrospective, prospective-scored, masked, excluded); velocities accessed (yes/no); freeze commit and date. Do not unmask anything until the protocol is fixed.

**3. The mock statistics have a narrower meaning than the presentation suggests (Discussion; covariance and flow summaries).**
- *The headline dev-seed number is a noise draw.* The QUMOND−NFW bend goes from −0.054 to −0.117 dex on the development seed. The 36-seed mean offsets are only 0.003–0.013 dex with a paired SD of 0.036 dex, so that shift is about a −1.7σ draw, not a transfer function. Lead with the 36-seed mean and SD.
- *Single-galaxy signal-to-noise.* The injected difference of 0.054 against SD 0.036 is about 1.5σ. My estimate from the quoted SDs is that shared noise barely correlates the QUMOND and NFW recoveries (ρ ≈ 0.1), so pairing buys little there; for QUMOND against local-vector I get ρ ≈ 0.5–0.6.
- *Classifier has no real power.* The uniquely-QUMOND band excludes the injected QUMOND value, so it fires only on noise excursions beyond the truth (6/36 against 1/36). Say this next to the rates.
- *Calibration size.* The band half-width is the 18th of 19 order statistics. That is nominally about 90 per cent coverage, with conditional coverage plausibly anywhere from roughly 0.78 to 0.98 for this one calibration draw. State the nominal level and this caveat.
- *Reuse of the 36 scored seeds.* The covariance and paired-SD analyses are post hoc and descriptive, which is acceptable. If any quantity derived from them enters a future protocol, the seeds become calibration data and the 6/36 and 1/36 rates stop being held-out. Say so explicitly.
- *Radial flow.* One seed, no radial-velocity term in the fit, and a non-self-consistent flow. The noise is shared with the no-flow run, so the shift divided by the noise SD is only a scale comparison. One sentence is enough; extra flow seeds are optional, because the claim is only that the reduction responds.
- *Mock covariance does not transfer.* A full-to-diagonal ratio of 0.91–1.06 at 36″ ring spacing and fixed geometry says nothing about the assumed 1 kpc correlation in NGC 7793 or about geometry-driven covariance in real tilted-ring fits.

**4. Nuisance treatment is asymmetric and the headline is conditional on it (§2; §3.2; NGC 2403).**
- *f_bend is conditional.* It is a ratio of distances between two fixed means at fixed rings, baryon map, ν, a₀, zero external field and one covariance model. It is not a power or a probability; the text says this once and the abstract should too.
- *The appeal of bends is nuisance-robustness, so the fair comparison is after marginalization.* The linearized test with assumed, unmeasured widths raises f_bend to 3–7 per cent while D_shape falls. Present that table as the main result, with fixed-halo numbers as the limiting case.
- *Unvaried QUMOND nuisances act on the slope.* The external field, the ν form, a₀ and distance all act on the outer slope, which is the favoured statistic. List them as limitations.
- *Inconsistent inputs.* NGC 7793 uses SPARC speeds with a 50° gas map without rescaling. Halo and disc stellar masses differ by up to 2.4 times. Either adopt the disc-mass assignment as the default or justify the split.

**5. Force accuracy and reproducibility (§2; NGC 2403 box tests; Data availability).**
- *Code agreement is not validation.* Agreement of two codes to 2.4×10⁻¹⁴ shows identical discretization, not accuracy.
- *Periodic images bias the favoured statistic.* In NGC 2403 the mean outer QUMOND speed rises by 3.2–3.4 km/s between 64 and 256 kpc boxes. That is a radial-slope bias. DDO 52 (64 kpc box only, 250 pc cells at 256³) has no box test, and its vertical resolution is not stated.
- *Remedy.* Cite an existing isolated analytic check if you have one, or add one spherical case. This is a single cheap run, not a campaign, and it is justified because the conclusions rest on percent-level slope differences. Otherwise soften to "periodic-box predictions" throughout.
- *Archive.* About 50 links pinned to different commits should become one tagged release with a DOI, including the 3DBarolo parameter files for the refit and the mocks. Move the GitHub footnotes out of the main text.

## Author decisions

1. Is the target claim "bends are weak diagnostics relative to fixed-family haloes" (short paper), or is Paper I also the candidate-screening record?
2. What is IC 1954's status: excluded under the two-frame criterion, or retained under a different, explicitly frozen three-ring protocol? Where is that protocol registered?
3. Which halo assignment is the default: disc mass or separate photometric mass?
4. Should the isolated-solver check be added, or the force claims softened?
5. Is the radial-flow test kept as one sentence or dropped?
6. Do the 36 scored seeds stay strictly descriptive, or are they reassigned as calibration for a future protocol (which forfeits the held-out rates)?
