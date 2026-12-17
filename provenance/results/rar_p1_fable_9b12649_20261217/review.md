# Referee follow-up: Paper I at 9b12649

**Basis.** I read only the supplied LaTeX, the previous report and the two DDO 52 summaries. I ran no code, opened no archive, saw no rendered figure and verified no citation. "Checked" means hand arithmetic on numbers quoted in the text.

## Q-GOAL

Yes. The manuscript now makes a defensible, clearly scoped negative result, and it does not discriminate ΛCDM from QUMOND in any observed galaxy.

- **Core result.** Against fixed-family NFW haloes, paired bends keep about 1–2 per cent of the squared shape separation (up to 8.5 per cent under the assumed correlation). The radial slope carries 96–99 per cent, and that is the nuisance-degenerate coordinate.
- **Strongest support is missing from the abstract.** A free monotone spherical halo reproduces the NGC 2403 QUMOND speeds to under 1 per cent of the quoted errors. The abstract says "four pilot galaxies" but never mentions NGC 2403.
- **Abstract tone.** It is now honest, but it reads as a list of disclaimers and omits the slope result.

## Q-LEAN

No new campaign is needed. Every essential item below is a text change or a number reported from outputs that already exist.

1. Correct the abstract's "at most 1.11 per cent" and add the slope and NGC 2403 sentences (issue 1).
2. Report the external-field response of the slope statistic from job 1767487, give the MOND-equivalent field strengths, and put "zero external field" in the abstract (issue 2).
3. Add one table of the four band half-widths and explain their size (issue 3).
4. Add the galaxy status table (issue 4).
5. Replace the pinned links with one tagged, DOI-bearing release, and remove draft markers (issue 6).

## Recommendation

**Minor revision before submission.** The scientific scoping problems that drove the earlier "major" verdict are fixed or disclosed. If the appendix screening log and the roughly 70 pinned links stay as they are, I would still expect an external referee to object to length and archive form.

## Ranked issues

**1. The abstract's headline number contradicts the body.**
- The abstract says bends retain "at most 1.11 per cent" in NGC 7793. Section 3.3 gives 1.39 per cent with the disc-mass halo, and below 1.51 per cent across four mass estimates and four grids.
- The 1.11 figure is the maximum over two reference calibrations on one grid. Quote the range or the 1.51 bound.
- Related: Section 3.2 gives halo-marginalized bend distances of 0.080–0.100, while the Discussion gives 0.080–0.090 for the fixed nominal predictions. Adding covariance cannot raise a distance for the same vectors, so these must refer to different configurations. Say which.

**2. The external-field experiment tests the bend, not the statistic the DDO 52 ranking rests on.**
- *What is tested.* The new paragraph reports only the three-ring bend (at most 0.0119 dex full-ring, 0.0638 dex in one sector). The manuscript wording matches the summary and correctly says the fields are imposed and unweighted.
- *What is not.* The QUMOND misfit in DDO 52 comes from the endpoint ratio (1.959 against an interval limit of 1.797, T ≈ 1.53). An external field mainly lowers outer speeds, so it acts on that ratio. The run already has the ring accelerations; report the change in the ratio, T and the shape distance, or state that those rankings hold only at zero field.
- *Scale.* The 0.001 and 0.01 a₀ values are Newtonian inputs. With the adopted ν they correspond to total MOND external fields of about 0.032 and 0.105 a₀ (my arithmetic). The internal accelerations at the three rings are about 0.14–0.18 a₀ from the published speeds. The upper case is therefore not a weak field. State the conversion; it is not an environment claim.
- *Size relative to the signal.* The full-ring shift is 22 per cent of the 0.054 dex model gap and is comparable to the natural-versus-robust map difference (0.0085 dex). The sector shift exceeds the gap. One sentence should say so.
- *Other galaxies.* NGC 7793, DDO 154 and NGC 2403 are zero-field only. The Discussion lists this, but the abstract does not. A scope clause is enough.

**3. The mock band widths look inconsistent with the scored scatter.**
- The unique-QUMOND interval and the injected value imply a QUMOND half-width of about 0.0715 dex. The 36 scored seeds give a contrast SD of 0.022–0.031 dex.
- A nominal 90 per cent band at 2.3–3.2σ means either a tail draw in the 19 calibration seeds or calibration errors not exchangeable with the scored set. Tabulate the four half-widths and state which.
- "36 held-out noise realizations per force prescription" suggests 144 independent trials. The noise is shared, so there are 36.
- The headline 6/36 and 1/36 come from the "supplementary" four-band comparison. State whether that rule was frozen before scoring; if not, it is post hoc.
- The 18/63/108 arcsec window paragraph introduces an undefined "prespecified window". Define it or cut it.

**4. Candidate status is described but still not tabulated.**
- The text now separates development (NGC 7793, DDO 154), prospective single bend then post hoc (DDO 52), retrospective (NGC 2403), and velocity-unaccessed screens. It also admits that prior exposure is unaudited and nothing is frozen for IC 1954.
- The requested status table is absent. NGC 1672 is neither excluded nor retained.
- The oracle arithmetic checks (18.8–24.9 per cent; 0.259–0.330 km/s). The plain conclusion, that the test is not confirmatory at realistic H I precision, is still unstated.

**5. Halo priors remain one-sigma boxes presented as bounds.**
- The ±0.15 and ±0.11 dex offsets define the family over which "at most", "every" and "minimum deficit" are claimed. "Restricted" appears once in Section 2; repeat it where the bounds are quoted.
- No default anchor is declared. The headline tables use the photometric masses, with the disc-mass results as sensitivity.
- The manuscript does not say whether the stellar-to-halo and concentration relations are calibrated at DDO 52 and DDO 154 masses. I have not checked this either.
- NGC 7793 still uses SPARC speeds with a 50° gas map without justification.

**6. Reproducibility and author-ready state.**
- The archive is worse than before: about 70 links to different commits, plus five new GitHub footnotes in the main text. The new box, Plummer and external-field archives are not in the Data availability section.
- It is not stated whether the 3DBarolo parameter files are included.
- Neither lagRamses nor the "reference code" is described or cited, and the text does not say which ran the Plummer test.
- Remove "Working draft, December 2026". Confirm author order (the draft has Ji Hoon Kim first). The A&A PDF footnote should be a citation.
- The introduction has four citations and no outline. The Discussion still introduces new results (control pairs, scalar law).
- "Agrees closely with QUMOND" in the Discussion overstates a bend with 0.101 dex uncertainty against a 0.054 dex gap. "Both reductions" still treats the degenerate refit as a peer.

**7. Plummer versus disc boundary accuracy: adequate, but unconnected.**
- The check is what was asked for, and the caveat about discs and adaptive meshes is correct.
- The quoted numbers are mutually consistent with an image error scaling roughly as (r/L)³ (my arithmetic):

| Case | r/L | Change |
|---|---|---|
| Plummer, box 32b | 0.25 | 5.36 per cent force deficit |
| Plummer, box 64b | 0.125 | 0.615 per cent force deficit |
| NGC 2403 outer rings, 64 to 256 kpc | 0.16–0.33 | 3.2–3.4 km/s rise in mean speed, about 5 per cent in force |
| DDO 52, 64 to 128 kpc | at most about 0.08 | 0.2 per cent |

- One sentence giving r/L for the science rings would tie the spherical test to the discs. It remains an indication, not a bound, because a spherical source does not exercise the non-spherical phantom density.

**8. Figures (captions only; I did not see the PDFs).**
- Fig. 4 encodes its grid order in caption prose ("from top to bottom within each row"). Put it in a legend.
- Fig. 3 plots the degenerate refit as an equal second data set. Mark it.
- Fig. 2 is full width for a sensitivity illustration.
- The mock results have neither figure nor table.

## Prior findings: status

| Prior finding | Status | Note |
|---|---|---|
| Mocks unlabelled in abstract | Fixed | "Synthetic", "one fixed source model" |
| Fractions without absolute distances | Partly | Distances in body; abstract gives one vague sentence |
| Fit ranking read as model selection | Fixed | "Provides no significance" |
| "Both reductions" overweights refit | Partly | Abstract fixed; Sections 3.6–3.7 and Discussion not |
| NGC 2403 deficit over-claimed | Fixed | Out of the abstract, conditions stated |
| Stellar-to-halo calibration range | Unaddressed | |
| IC 1954 inconsistent exclusion, nothing frozen | Fixed | Ineligible; exploratory; nothing frozen |
| "Upper bound on minimum power" wording | Fixed | |
| "Blind" wording | Mostly fixed | Labels and archive names still say "blind" |
| Status table | Unaddressed | |
| Dev-seed number leading | Mostly fixed | 36-seed SD leads; not called a roughly −1.7σ draw |
| Classifier power, calibration level, seed reuse, covariance transfer | Fixed | |
| Marginalized table as main result | Unaddressed | Still prose |
| Unvaried QUMOND nuisances listed | Partly | Listed in Discussion; external field tested on bend only |
| Inconsistent inputs, halo default | Partly | Disclosed, not resolved |
| Code agreement is not validation | Fixed | |
| Isolated analytic check, DDO 52 box test | Fixed | |
| Single DOI archive, footnotes out of text | Unaddressed (worse) | |
| Screening log to one paragraph | Partly | Moved wholesale to Appendix A |
| Mocks into Results, short conclusions | Partly | Moved; no table; Discussion still has new results |
| DC14, local vector, smooth control undefined | Fixed | |
| Optional cuts (P_correct, S(u) proof, K_z, coreNFW, flow) | Mostly not taken | Still optional |

## Author decisions

1. Which halo anchor is the default for the headline numbers: photometric or disc mass?
2. Was the four-band rule frozen before the 36 seeds were scored?
3. Does Appendix A stay in Paper I, or become a status table with the log deferred to Paper II?
4. What is the author order?
