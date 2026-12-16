# Three-dimensional NGC 3351 reference fields

Grammar 1764226, revision cb01b270, 480³ with 4 arcsec cells. [Source selection and molecular masks](../tco3351_1764207/README.md) are fixed. The 104 arcsec outer sectors are outside the CO footprint. The two masks describe the same emission. Positive pixels contribute molecular mass with helium at 4.35/0.65 in solar masses per square parsec per K km/s. The control omits molecular gas.

The [solver](../../tools/tfield3351.py) takes the 1_25p5 geometry with intrinsic axial ratio 0.2 and a distance of 10.1 Mpc. Exponential heights of 0.30, 0.15 and 0.10 kpc for stellar light, atomic and molecular gas are exploratory. All light follows the disc. No separate bulge, gas flow or live halo is included. The periodic uniform NumPy calculation uses two Poisson solves with the simple interpolating function. It cannot validate AMR boundaries or lagRamses evolution.

[Ring speeds](rings.csv) in km/s are derived from azimuthal mean radial forces. [Opposite sectors](bends.csv) use the half-difference of inward radial accelerations at 72 arcsec minus its average at 40 and 104 arcsec, then average over a 15 degree sector. Forces are in units of 1e-10 m/s². The signed difference is QUMOND minus baryons plus a concentric photometric NFW halo. The latter halo contributes zero to this odd statistic. Raw and centre-subtracted mismatches are the largest absolute log10 baryonic force ratios across radii and rays. The central vector is averaged over the nearest eight cells. The two sector orientations overlap.

The archive forces.npz holds baryonic, QUMOND and baryonic plus NFW accelerations in that order, each over three radii and 360 disc azimuths. No observed velocities enter this test. Verify with `sha256sum -c artifacts.sha256`.
