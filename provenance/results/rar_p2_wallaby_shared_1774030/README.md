# Do common-trend libraries generalize to unmodified mock spectra?

Grammar 1774030 reproduced all 288 score rows from the
[shared-trend experiment](../rar_p2_wallaby_shared_1774012) byte for
byte. It also reproduced the 12 counts and median log likelihood ratios
for unmodified curves in the earlier [DR1 analysis](../rar_p2_wallaby_cross_1773764)
and checked their first moments against the original predictions.
The label physical means the original conditional QUMOND and NFW mock
curves. No measured rotation velocities or cosmological haloes entered.

The classifier averages likelihoods from two stellar prescriptions with
equal weight. Counts give correct choices among 768 six-galaxy surveys
per true model. S denotes constant star formation and F formed stellar mass.

| Reference | Input | S QUMOND | S NFW | F QUMOND | F NFW |
|---|---|---:|---:|---:|---:|
| Independent shared trend | Same prescription | 623 | 633 | 677 | 653 |
| Independent shared trend | Original | 452 | 516 | 522 | 471 |
| Original | Independent shared trend | 297 | 488 | 265 | 558 |
| Original | Original | 768 | 768 | 768 | 768 |

For the second row, balanced accuracy fell to 63.0% and 64.6%. Omitting
group 42921 (J124433-021916) gave 782 and 781 correct out of 1536,
respectively. Omitting 42847 (J124350-003344) gave 1170 and 1254. The
latter omission had reduced accuracy in the matched experiment. These
are sensitivity checks on the same six pilots. They do not justify
dropping either galaxy from the sample.

The imposed common trend distribution can fail to cover the true smooth
rotation curve. The mismatch affects the whole line profile. The scores
therefore do not measure curvature alone. Before unblinding, fit the
smooth component separately under each model in the forward likelihood
and test coverage using unmodified mock spectra with known input trends.
