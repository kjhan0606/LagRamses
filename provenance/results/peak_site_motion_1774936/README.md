# Does gas translation explain the opposite initial signs?

Grammar 1774936 remeasured the registered MUSIC sites at z = 99 in the
100 Mpc/h parent. At 23 of 54 Q-selected gas peaks the two initial
conditions give opposite signs of the smoothed gas contrast rate.
All 23 persist in apertures moving with the gas. In the Q input 30 peaks
have positive rates and 24 have negative rates. In the LCDM input 21
have positive rates and 33 have negative rates. At these 54 positions
neither translation nor replacing the mass flux by the velocity alone
changes any sign. Keep both signs in the matched zoom sample.

For each model we used its own density-weighted mean peculiar velocity
u within a Gaussian of width one cell, truncated at four cells. The
moving rate is the negative smoothed divergence of (1 + delta)(v - u)
divided by a, with u held constant across each aperture. The centered
derivative acts on the same periodic grid as in 1774616. The fixed rates
agree with that measurement. Adding (100, -27, 53) km/s to the gas
velocities at the Q sites leaves the moving and linear rates unchanged
within the test tolerances.

Translation can matter elsewhere. At 8192 random positions, moving the
aperture changes 144 LCDM signs and four Q signs. At 13610 LCDM peaks
it changes six Q signs and no LCDM signs. The result applies to this
phase realization and filter. It measures instantaneous compression,
not the subsequent fate of a material patch. The Q initial conditions
use baryon-only GR transfers. The difference predates modified gravity
evolution and cannot establish an RAR prediction.

Run `sha256sum -c artifacts.sha256` here. motion.npz keys give the site
sample followed by the model (q or l). Columns give the fixed, moving,
linear and moving-minus-fixed rates in inverse Myr in the order of
sites.npz from 1774616. The opposite-sign arrays follow the first three
columns. The full input manifest applies in
/gpfs/kjhan/RAR_QUMOND/analysis/peak_site_motion_1774936.
