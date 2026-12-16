# Competing core scales in the synthetic training problem

Grammar 1762539 at 7c88ff3a repeats the [continuous scale search](../hgjoint_1762522/README.md) for the pseudo-isothermal family. This research made use of data from WSRT HALOGAS-DR1. No observed kinematics enter.

The [diagnostic](../../tools/hgbranch.py) splits the search grid near 24 arcsec, between the previously seen small and large solutions. Check the training optimum against the previous searches at weights 0 and 0.01. Locate equality of the two minimized squared scores by Brent's method where their order reverses. Require both minima to be interior and both to match the full-range minimum at the crossing. The barrier column is the score near 24 arcsec divided by the common minimum. It probes an intervening point without locating the maximum. No held errors enter the root search.

In [summary](summary.csv), cross gives the weight at equal training score. Blank entries indicate no reversal bracketed. The [cases](cases.csv) report both tied solutions and their mean and bend errors separately. Units follow the parent analysis. These weights describe a chosen mathematical loss, without a physical interpretation as observational errors or model probabilities.

All six searches show a crossing between 0.00630 and 0.00987 (rounded). On the fine mesh, H=4 gives scales 14.05 and 36.43 arcsec at w=0.006692 with M/L 0.5335 and 0.6024. H=8 gives 14.43 and 42.40 arcsec at w=0.008842 with M/L 0.5266 and 0.6143. At the ties the large-scale solution reduces the held 88 arcsec bend RMS from 0.01168 to 0.00592 and from 0.00948 to 0.00391. Its held mean RMS is slightly larger in both cases. The competing solutions show why an arbitrary weight or scale restriction can change a model ranking. Use independent stellar and halo information and a noise model before drawing an observational inference.

Verify with `sha256sum -c artifacts.sha256`.
