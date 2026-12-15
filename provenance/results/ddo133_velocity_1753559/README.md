# DDO 133 synthetic ring speeds

Grammar array 1753559 used [revision 12aed96](https://github.com/kjhan0606/LagRamses/tree/12aed96dd898993e2bcabf50dc67809e4250ff43).
The four tasks combine the [forces](../ddo133_mass_1753409/README.md)
and [first harmonic operators](../ddo133_weights_1753429/README.md)
at the P3 centre with position angles 0° and 20°, followed by the
Iorio centre at the same two orientations.

Each products/speeds.npz key has five fields in order.

- M/L index 0, 1, or 2 corresponds to 0.5, 0.3, or 0.7.
- Stellar light ends at 170.5 arcsec (cut) or 414 arcsec (extended).
- The H I source for gravity uses natural or robust weighting.
- The grid is base, wide, or fine.
- The halo assignment follows the current stellar mass (assigned) or
  the mass at M/L 0.5 (held). DC14 retains the varied stellar mass
  in the profile response. QUMOND has no dark halo.

The axes of each array are projection, speed prescription, model,
and ring. Speeds are in km/s. The [source code](../../tools/ddo133_velocity.py)
lists the six projections and eight prescriptions in ALL and TYPES.
Each profiles.csv lists model rows and offsets. The rings run from
110 to 165 arcsec in steps of 11 arcsec.

The primary prescription uses the azimuthal mean of the inward force
over 256 directions and interpolates squared speeds on a radial grid
with 0.5 arcsec spacing. The first harmonic uses 256 target angles.
The additional local prescription uses the original force at each
emitter without subtracting the acceleration at the origin. Any
nonpositive squared speed among contributing samples invalidates
all six rings for the affected model and projection. The local
prescription tests sensitivity to the order of averaging.

The leakage table reports the linear response to a flat tangential
speed inside two radii. The ratio divides the inner contribution by
the response for constant speed at all radii. The response can have
signed weights. The ratio measures neither an enclosed flux fraction
nor an actual velocity contamination. No measured velocities enter.
