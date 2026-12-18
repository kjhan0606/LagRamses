# Astra 6.3 review of research alignment, 19 December 2026

The user requested an independent assessment of alignment between the
RAR research goal and the active work. Astra 6.3 reviewed the local
manuscripts, selected result archives, submitted job scripts and the
Grammar queue. The reviewer did not modify files or jobs. Queue status
is a time-specific observation, not a guarantee of later state.

## Assessment

The Lambda-CDM versus QUMOND question, followed by BIMOND and possibly
FDM, matches the stated programme. The work priorities need correction.
Pilot force diagnostics, early fixed-grid growth and mock observations
are prerequisites or limitations, not a measurement of the RAR in formed
galaxies and not independent evidence for a gravity theory. The reviewer
recommended concentrating new work on the decisions below.

1. **Construct a defensible galaxy comparison.** Equal primordial seeds
   give common phases but do not imply that a galaxy forms at the same
   location in two cosmologies. The Lambda-CDM-selected Group 434
   region is underdense in the QUMOND z~49 parent. The provisional
   z~19 fixed-grid run 1778870 also gives a one-cell-smoothed maximum
   density contrast of -0.315 in the original mask and 18.65 in the box.
   This diagnostic is not a Lagrangian trace, a validated restart or a
   formed galaxy. The box peak is near a periodic boundary. An earlier
   translation test 1767144 supports registration of the earlier peak,
   but does not establish the validity of the later solution. Select and
   trace material from both model-specific parent samples and document
   failures to form a counterpart. Also compare galaxies matched by
   observable baryonic properties, without assuming equal seeds provide
   equivalent galaxies. A genuine rotating galaxy, at least one million
   high-resolution particles per galaxy and force convergence at the
   observed radii remain unproven.

2. **Connect the missing matched Lambda-CDM runs.** The scripts for
   jobs 1778577 and 1778772 prepare target-epoch candidate namelists
   after the QUMOND segment 1777535. They do not launch the corresponding
   L14 and L13 Lambda-CDM evolutions. Confirm the actual antecedent outputs
   and then launch the two matched-epoch simulations and their comparison
   with the normal duplicate, physics, storage and output checks. The
   reviewer saw no such dependent evolution in the queue at the time of
   review. Keep the separate Group 434 z49 full-physics paired chain
   1765640 -> 1778681 -> 1778717 -> 1778718 distinct from the baryon-only
   Newtonian control chain 1774968 -> 1778751 -> 1778760. The latter is
   a gravity diagnostic, not the Lambda-CDM science comparison. Keep the
   DMO dwarf parent and target chain 1774170--1774176. Do not release the
   user-held 1767881 or assume its dependent 1767901 is progressing.

3. **Make each numerical test decide a physical question.** In the
   early 729 pc spherical-window diagnostic 1778969 the native
   reconstruction differs from the saved L14 force by 0.94%, while the
   saved L13 and L14 forces differ by 11.44%. The windows overlap and no
   disc exists at this epoch. Neither number is galaxy rotation-curve
   convergence. Future gates must measure the relevant force and circular
   speed after a galaxy forms, alongside particle count and contamination.
   Job 1778518 `plus` repeats the basic inputs in 1778519 `both`; verify
   results and submission arguments before any cleanup. A different
   `reversed_n` control has a distinct purpose. No cancellation was
   recommended on the basis of names alone.

4. **Close Paper I and make Paper II genuinely independent.** Paper I
   should report that its selected local statistic can discard much of
   the difference between specified fixed predictions. It does not
   establish a preferred gravity model. For Paper II the reviewer
   recommends preregistering the full rotation curve as the primary test
   and gas-associated local features as a secondary test. This is a
   proposal, not a previously frozen rule. Before unblinding velocities,
   evaluate power and false-selection rates for both model directions on
   independent mocks and allow an inconclusive outcome. Existing
   abstention simulations select NFW correctly in zero of 384 instances
   for each stated prescription, so mock forced-choice accuracy alone is
   inadequate. Give first attention to the two candidates that passed the
   existing imaging screen, J125956-192430 and J130235-113803, while
   completing their remaining quality and independence checks. The
   separate sources J130311-172230 and J130323-172339 do not overlap each
   other in the prior mask test. Their unresolved issue is projected
   proximity to J130314-172514. The later moment-zero cutout checks
   1778973 and 1778978 did not resolve that third-source issue. Avoid
   repeating the same two-source test.

5. **Keep speculative extensions conditional.** Paper III remains a
   restricted halo-family result until an independent observational test
   and alternative halos support a broader claim. The existing Milky Way
   candidate passes the target sign for five of thirteen baryon models,
   so the proposed independent gate is not met. The existing BIMOND
   background and static two-sector solver are not a complete stable
   relativistic cosmology or validated density and velocity transfer
   functions. Derive and test one specified action, stability, species and
   nonrelativistic limit before treating BIMOND as a matched cosmological
   zoom. FDM is a later extension, not a prerequisite for the first
   Lambda-CDM--QUMOND galaxy comparison.

## Evidence and scope

- [Paper I](../../../../../manuscript/paper1.tex) and [Paper IV](../../../../../manuscript/paper4.tex) distinguish pilot fields and early growth from formed galaxies.
- [Early two-model site comparison](../../results/peak_parent_ltime_1776066/README.md), [periodic translation test](../../results/g434_qumond_parent_translate_1767144/README.md), and [provisional z19 output](../../results/g434_qumond_parent_z19_1778870/README.md).
- [L14 target-epoch setup](../../tools/peak_zoom_sync.sbatch) and [L13 setup](../../tools/peak_cut13_sync.sbatch) create inputs rather than submitting evolution.
- [Force decomposition and convergence](../../results/peak_lcdm_components_1778969/README.md).
- [Independent candidate imaging](../../results/rar_p2_dr2h_select_1773332/README.md) and [projected third-source test](../../results/rar_p2_dr2h_confusion_1773318/README.md).
- [Paper III independent test](../../../../../manuscript/PAPER_III_INDEPENDENT_TEST.md) and [BIMOND cosmology options](../../results/bimond_cosmology_options_20261217/README.md).

Astra's assessment is advice grounded in the checked materials, not a
journal review, proof of physical stability or a prediction of acceptance.
