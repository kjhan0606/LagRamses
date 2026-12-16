# NGC 2403 with a mass-compensated soliton interior

Grammar job 1766610 completed in 2 s with exit 0 and passed the
input and result checksum checks. The calculation uses the
archived FR02 gas, SPARC stellar light and 64 observed radii, and
the existing independently calibrated nominal NFW halo and
three-dimensional QUMOND force. Each of the four adopted stellar
mass-to-light ratios uses identical baryonic accelerations for
all halo models. No observed speed is used to fit the soliton.

The prescribed soliton uses the profile of
[Schive et al. 2014, Eq. (3)](https://arxiv.org/pdf/1407.7762).
For each fixed core radius we match density and enclosed dark mass
at one join in the range from one to three core radii. The spherical
acceleration outside the join is exactly the nominal NFW acceleration.
The derived particle mass follows from the soliton normalization.
The same matching conditions also give one core with the particle
mass used in the wave tests, 1e-22 eV/c². The join preserves density
and enclosed mass. It permits a change in logarithmic density slope.

| Core radius (kpc) | Join radius (kpc) | Particle mass (1e-22 eV/c²) | Rings inside join | Maximum speed difference from NFW at M/L=0.5 (km/s) |
| ---: | ---: | ---: | ---: | ---: |
| 0.250 | 0.301 | 3.575 | 0 | 0 |
| 0.500 | 0.613 | 1.283 | 0 | 0 |
| 0.593 | 0.731 | 1.000 | 0 | 0 |
| 1.000 | 1.269 | 0.467 | 2 | 0.219 |
| 2.000 | 2.700 | 0.175 | 17 | 3.635 |

The first available radius is 1.06 kpc. The fiducial particle
mass has no effect on any of the 64 predicted speeds in this
exact exterior-matching construction. For the 2 kpc sensitivity
case the largest speed shift at M/L=0.5 is a decrease of 3.64 km/s,
and none of the tested local contrasts exceeds its individual
diagonal error estimate. The shifted curve has a 26.63 km/s
unweighted rms error relative to the observed speeds. The fixed
NFW and QUMOND values at the same stellar normalization are
26.43 and 9.55 km/s respectively. These descriptive comparisons
condition on each model and the input baryons.

At M/L=0.7 the outermost observed ring at 20.87 kpc requires
about 7.44e10 solar masses of enclosed dark material under
spherical Newtonian inversion. The fixed halo supplies
3.27e10 solar masses there for every core in the table.
Observed speed errors propagate to enclosed-mass intervals in
rings.csv. Adjacent decreases of the inferred central values
are retained as measurements. We do not differentiate the
noisy enclosed masses to infer a density.

Astra reviewed the matching design. The comparison isolates
central mass redistribution at fixed exterior force. The
inferred profile parameters are conditional on the model and
are not particle mass constraints. The FDM halo is prescribed.
A live wave calculation would need a phase space or wave
initialization and relaxation in the disc potential before the
time-dependent force could be compared. The initial analysis
attempt 1766605 lacked an imported workspace module. Job 1766608
verified the four fixed core radii after the import was changed
to the shared force constant. The final job adds the fiducial
mass case and preserves the four earlier scenarios.
