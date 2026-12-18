# Which initial peaks are gaining gas?

Grammar 1774633 reconstructed eight pairs of 100 Mpc/h boxes at z = 99.
The two inputs share Gaussian phases. Q uses GR baryon-only transfers and
a Lambda-like background. LCDM contains gas and displaced CDM particles.
We found peaks in the Q gas or LCDM total matter contrast, using the
same one-cell Gaussian and Fourier radii 4 through 112 as in 1773452.
The threshold is twice the rms of each filtered field. Each draw also
includes 8192 uniform positions. The results below pool sites across
draws. Neighbouring peaks and overlapping samples are correlated.

We measured the instantaneous gas contrast rate at the same positions
from the negative divergence of (1 + gas contrast) times peculiar velocity.
The stencil uses centered differences and a one-cell Gaussian smoothing.
A positive value means a local increase at a fixed comoving location.

| Selection | Count | Q positive | LCDM positive | Both positive | Opposite signs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Q gas peaks | 414 | 236 | 180 | 121 | 174 |
| LCDM total matter peaks | 107917 | 54008 | 107917 | 54008 | 53909 |
| Uniform | 65536 | 32472 | 32082 | 17446 | 29662 |

## Sensitivity to modes longer than 25 Mpc/h

With those modes removed from gas density and velocity before forming
the flux, the Q rate was positive at all 414 Q peaks. Adding them changed
178 signs (43.0%). This fraction ranged from 34.6% to 48.1% across draws.
At LCDM peaks the LCDM rate stayed positive in both calculations.
At uniform locations the Q rate changed sign at 31192 positions and
the LCDM rate at 6719. Removing long waves from the divergence after
forming the flux gave the same Q signs at the 414 Q peaks but changed
124 Q and 1127 LCDM signs relative to removal before multiplication at
the uniform sites. The before and after operations need not commute.

## Reconstruction and scope

The Fourier reconstruction excludes Nyquist planes. The first draw
recovered all 54 Q positions and 13590 of 13610 registered LCDM positions.
It found 13615 LCDM peaks. The common locations and all 8192 shared random
sites agree in full-band rate sign with [the MUSIC data](../peak_site_transport_1774616/README.md).
The maximum relative L2 rate error there was below 9e-5. Subsequent
evolution tests use the original MUSIC coordinates and rates.

This measures the effect of selecting on short modes and changing the
wavelength range in the input. It cannot diagnose a nonlinear gravity
law, predict halo formation or establish that the transfer functions
describe relativistic MOND. A cosmological comparison should report all
three selections and both initial signs, including failures to form a
galaxy. Conditioning on simultaneous positive rates would discard most
of the Q-selected positions. Job 1774652 will partition the matched
changes by initial signs only after the three snapshots pass verification.
