# NGC 3621 joint stellar normalization and odd-light test

Grammar 1761535 at e2dadd3d uses the archived [gas field](../n3621_relative_1761289/README.md) and [stellar sectors](../n3621_odd_1761315/README.md). Both fields are centre-subtracted. The velocity blind remains intact. The original 0.05 dex threshold applies simultaneously to eleven opposing pairs at each of three radii. Each [case](joint.csv) uses a single global W1 mass-to-light ratio m between 0.5 and 0.7 and a single fraction p between zero and one of the measured odd stellar component. This fills the gap between the two [endpoint tests](../n3621_interval_1761339/README.md).

For fixed gas G, even stellar field E and full-minus-even field D the inward acceleration is G + m E + q D, where 0 ≤ q = mp ≤ m. At each trial tolerance t, enforce both signs of a − b ≤ tanh(t ln(10)/2)(a + b) for every opposing pair a,b. The sum stays positive throughout by checking the four vertices of the parameter domain. These linear inequalities imply both projections are positive. Test feasibility with HiGHS after scaling all accelerations for one case by a common positive number. Recompute the worst log ratio at every feasible solution. Bisect the tolerance to a numerical bracket at most 10⁻⁶ dex wide and separately test the original threshold. The [script](../../tools/n3621_joint.py) checks a synthetic interior optimum and a failing case with an analytic minimum. The bounds are numerical and conditional on the input fields.

Each [summary row](summary.csv) groups 48 overlapping reconstructions from four origins, two softenings, two radial profiles and three background shifts. The five triples and two angular samplings share data. Counts measure sensitivity to assumptions, with no independent galaxy replication.

## Results

None of the 480 cases reaches 0.05 dex. With 16 sectors the best worst-pair mismatch lies between 0.0610894 and 0.0610904 dex. A feasible upper witness uses the survey origin, 16 arcsec smoothing, the clipped profile shifted by −1 MAD, m = 0.7 and p = 0.07838. With 32 sectors the bracket is 0.0990667 to 0.0990676 dex. The witness uses the survey origin, 32 arcsec smoothing, the clipped profile shifted by +1 MAD, m = 0.7 and p = 0. Both triples have middle radius 616 arcsec. The change of preferred smoothing and background makes a single fitted light reconstruction unreliable.

Keep NGC 3621 outside the prospective matched sample. The test leaves radial variations in mass-to-light ratio, missing gas, different deprojections and alternative centre dynamics open. It constrains sample eligibility under the stated assumptions and supplies no evidence for either gravity law.

Verify the retained files with `sha256sum -c artifacts.sha256`.
