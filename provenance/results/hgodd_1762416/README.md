# Omitted bend stability in NGC 4414

Grammar 1762416 at f07c427c uses the [periodic components and omitted fits](../hgpml_1762402/README.md) and the [static QUMOND fields](../hgq_1762368/README.md). This research made use of data from WSRT HALOGAS-DR1. No observed velocities or spectra enter.

For each matched height and mesh the [analysis](../../tools/hgodd.py) predicts each omitted triple from the other two and checks M/L and RMS against the archived table. It then projects the eleven signed residuals on the complement of sine and cosine columns through odd order m. The m=0 row is unchanged. For m=1 remove a dipole. For m=3 remove both first and third harmonics. The projection acts on the omitted residual with the stellar coefficient held fixed. The omitted directions enter the angular projection. This stress test allows nuisance freedom within the test vector and is not an out-of-sample prediction of those angular coefficients.

Only directions within 28.125 degrees of each major axis are available. A few harmonics can approximate many smooth signals on such a short arc. Their removal neither identifies the source of a mode nor proves that a particular halo can realize it.

[Cases](cases.csv) list the projected accelerations in 10⁻¹⁰ m/s². The [summary](summary.csv) gives fine RMS, RMS change for box and spacing and RMS difference of the two fine height vectors. Stable counts rays retaining the fine sign on both other meshes at the same height and on the fine mesh at the other height. Retained gives the RMS fraction relative to m=0. Peak share is the largest single-ray fraction of the squared norm. Neighbouring directions are correlated.

At 88 arcsec the unprojected spacing change is about 14–17 percent of the residual and the height change about 34–52 percent. Removing the first harmonic leaves about 27 percent of the amplitude. Removing first and third leaves 24.9–25.0 percent, with 10/11 stable signs and spacing changes of about 25–32 percent of what remains. The analogous spacing fractions at 72 and 104 arcsec are about 73–75 and 49–53 percent respectively. These are numerical sensitivity measures, not statistical errors. Assess the effect of the H I beam before considering the higher modes observable. The joint selection failure remains in force.

Verify with `sha256sum -c artifacts.sha256`.
