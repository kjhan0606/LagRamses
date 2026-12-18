# Reproduction of the incorrect post-step AGN particle count

Grammar 1772761 repeated the one-step L13 setup from 1772687. Its
postprocessor rejected the original inventory. Grammar 1772785 read those
same logs, required the original error signature and independently checked
the live lists and free lists on eight ranks. The original active-grid
diagnostic counted 49,944,374 CDM slots, revisited 155,635,921 entries
and encountered 4,425 invalid references at step 1. It mixed stale child
heads with active base lists and omitted reception lists. Repeated visits
can also occur at other stages. They do not count distinct particles.

The base lists contained 49,953,121 CDM particles, including 381,415 in
reception grids. Their mass was 0.8434866692372992 in code units. Both
aggregate fingerprints matched the later level-1 gather. This test covers
the live plus free partition of the local particle arrays and two hashes
of non-position state. It cannot establish exact equality of all IDs or
coordinates. The original failure is preserved as a negative control.

The source revision for the diagnostic executable was adaaf201.
Run sha256sum -c artifacts.sha256 here. The complete run.log and other
inputs referenced by log.sha256 and inputs.sha256 remain in the original
Grammar run directory under runs/lcdm_peak_base_tree_1772761.
