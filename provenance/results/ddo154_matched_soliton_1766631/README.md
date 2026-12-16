# DDO 154 inner H I rings with a mass-compensated soliton

Grammar job 1766631 finished in 71 seconds with exit 0, peak job-step
RSS 2,443,044 KiB, and no snapshots. Inputs and outputs passed their
checksum checks. All eight combinations of grid and gas scale height
reproduced the archived Newtonian baryon and QUMOND speeds at the 12
reference radii to a relative tolerance of 5e-11. The same calculations
sampled the 26 native rings from the Iorio et al. (2017) online table
at 4.04 Mpc, retaining both the measured rotation speeds and the
published pressure-corrected circular speeds. The innermost ring is
at 15 arcsec or 0.294 kpc. The DDO 154 cube used for those kinematics
was smoothed to a 15 arcsec beam
([Iorio et al., Table 1](https://academic.oup.com/mnras/article/466/4/4159/2712521)).

The stellar mass-to-light ratio is 0.5 for both photometric halo
assignments. The calculation uses nominal NFW halo parameters and
gas exponential scale heights of 0.20 and 0.65 kpc. Three cell widths
from 0.250 to 0.0625 kpc and a same-cell-width box comparison cover
the numerical sensitivity of the prescribed baryon force. The
[Schive et al. soliton](https://arxiv.org/abs/1407.7762) matches the NFW
density and enclosed dark mass at the join. No rotation speeds enter
the halo or soliton normalization.

| Halo photometry | Core radius (kpc) | Join radius (kpc) | Native rings inside join | Peak speed decrease across the eight grid and thickness combinations (km/s) |
| --- | ---: | ---: | ---: | ---: |
| SPARC | 0.697 | 0.924 | 3 | 3.99–4.07 |
| Zhang et al. | 0.725 | 0.987 | 3 | 4.10–4.19 |

The table uses the benchmark particle mass of 1e-22 eV/c². The earlier
force table started at 1.175 kpc and had zero rings inside either join.
At 0.294, 0.588 and 0.881 kpc, the new speed changes have magnitudes of
3.99–4.19, 1.30–1.58 and 0.02–0.11 km/s, respectively. The RAR residual
decreases by 0.244–0.274 dex at the innermost ring relative to NFW
because the models share the same baryonic acceleration. The largest
speed change is 1.80–1.89 times the published marginal circular-speed
error at that ring. This ratio is descriptive. It does not account for
beam convolution, ring covariance, centre or inclination uncertainty.
The soliton and NFW speeds are identical from 60 arcsec outward.
At 30 arcsec the soliton still exceeds the pressure-corrected speed by
5.56–7.02 km/s. QUMOND exceeds it by 3.40–5.45 km/s in the same suite.
The two photometric choices and four fixed-radius sensitivity cases are
provided in the machine-readable results.

This force experiment prescribes the soliton and fixes its outer halo.
Its parameters and per-ring residuals are conditional on that model.
The localization puts the strongest signal within the innermost beam
radius and motivates a forward comparison of beam-convolved H I cubes,
with a shared gas distribution and a model for pressure support, before
estimating model discrimination. Dynamical FDM predictions also require
a live wave halo relaxed in the disc potential.
