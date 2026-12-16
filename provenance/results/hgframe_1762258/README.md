# Dependence of opposing radial accelerations on the reference frame

Grammar 1762258 at 7d1f7ea9 uses the [fixed HALOGAS and S4G force maps](../hgmatch_1762246/README.md) without kinematics. This research made use of data from WSRT HALOGAS-DR1.

The [calculation](../../tools/hgframe.py) extends the [Circinus linear programme](../circ_ml_1761692/README.md) to bound the minimum possible maximum log mismatch. All 33 pairs in a triple share one stellar M/L between 0.5 and 0.7. Free=0 retains the original centre subtraction, with every original pass or failure independently reproduced. Free=1 adds an arbitrary constant planar vector, separately for each triple. This deliberately generous freedom tests sensitivity to the frame. It is neither a measured acceleration nor a treatment of the MOND external field effect. It cannot compensate for changes of centre position, inclination, or spatially varying streaming.

At tolerance D dex set η = tanh(D ln(10)/2). Minimize the common slack on |d + u·n| ≤ η m with opposing half difference d, mean m and radial unit vector n. The [cases](cases.csv) give the optimal slack, M/L and vector at D=0.05. Slack and vector use units of 10⁻¹⁰ m/s². Negative slack requires positive corrected inward forces and a feasible match. Each linear solve checks primal and dual objectives. Independently bisect η on [0,1] for 19 iterations and convert the endpoints back to dex. The [summary](summary.csv) gives the best lower and upper endpoints per group. These numerical brackets condition on the input mass maps and do not include observational uncertainty. Sym=1 artificially averages the two opposing stellar contributions. Counts include repeated geometries.

Retaining measured light asymmetry, the most favorable centre-subtracted mismatches are 0.18484 dex for NGC 2541 and 0.08358 dex for NGC 4414. With free frame shifts, NGC 2541 still fails all 64 cases (best 0.06826 dex) and NGC 4414 passes all 96 (best 0.00915 dex). This makes the latter sensitive to the frame prescription. Check one common offset per galaxy geometry before interpreting the change. No velocity data were opened.

Verify with `sha256sum -c artifacts.sha256`.
